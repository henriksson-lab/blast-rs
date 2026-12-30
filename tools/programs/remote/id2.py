"""A stand-in for NCBI's services "ID2" and "ID1", which give GenBank's entries, for tests on this machine only. All its entries are made up.

A `Server` listens on a port of its own, and takes requests over a plain connection as well as over HTTP. It keeps the text of the
requests in `log`. `blobs()` makes the entries from the sequences of the databases that cases.py makes.
"""
import gzip, random, re, socket, threading, zlib
from concurrent.futures import ThreadPoolExecutor
import asn


# BER, as NCBI writes it
def seq(members=(), **kw):
    return b"\x30\x80" + b"".join(member(i, b) for i, b in members if b is not None) + b"\0\0"


def member(i, b):
    return (bytes([0xA0 + i]) if i < 31 else bytes([0xBF, i])) + b"\x80" + b + b"\0\0"


def seqof(items):
    return b"\x30\x80" + b"".join(items) + b"\0\0"


def setof(items):
    return b"\x31\x80" + b"".join(items) + b"\0\0"


def value(tag, b):
    n = len(b)
    if n < 128:
        return bytes([tag, n]) + b
    size = n.to_bytes((n.bit_length() + 7) // 8, "big")
    return bytes([tag, 128 + len(size)]) + size + b


def integer(n, tag=2):
    return value(tag, n.to_bytes(n.bit_length() // 8 + 1, "big", signed=True))


def enum(n):
    return integer(n, 10)


def string(s):
    return value(0x1A, s.encode())


NULL = b"\x05\0"


def parse(d, p=0):
    """(tag, content, start, end) where the content is a list or bytes"""
    start, tag = p, d[p]
    p += 1
    if tag & 31 == 31:
        tag, p = 0xA0 + d[p], p + 1
    n = d[p]
    p += 1
    if n > 128:
        k = n & 127
        n, p = int.from_bytes(d[p:p + k], "big"), p + k
    elif n == 128:
        items = []
        while d[p:p + 2] != b"\0\0":
            items.append(parse(d, p))
            p = items[-1][3]
        return tag, items, start, p + 2
    if tag & 32:
        end, items = p + n, []
        while p < end:
            items.append(parse(d, p))
            p = items[-1][3]
        return tag, items, start, end
    return tag, d[p:p + n], start, p + n


def show(node):
    tag, content = node[:2]
    if isinstance(content, list):
        inner = " ".join(map(show, content))
        return f"{tag - 0xA0}:{inner}" if tag >= 0xA0 else "{" + inner + "}"
    return repr(content.decode("latin-1")) if tag == 0x1A else str(int.from_bytes(content, "big", signed=True)) if tag in (1, 2, 10) else "NULL" if tag == 5 else f"{tag}'{content.hex()}'"


def members(node):
    """the members of a sequence, by number"""
    return {t - 0xA0: c[0] for t, c, _, _ in node[1]}


def choice(node):
    """(number, value) of the choice in a member"""
    return node[0] - 0xA0, node[1][0]


def number(node):
    return int.from_bytes(node[1], "big", signed=True)


KINDS = dict(gb=4, emb=5, sp=7, ref=9, gi=11, tpg=15)


def sid(id):
    """"gi|1", "ref|NM_1.1", "pdb|molecule|chain|release" or "gnl|database|tag" as a Seq-id"""
    kind, x = id.split("|", 1)
    if kind == "pdb":
        mol, chain, rel = x.split("|")
        date = member(1, seq([(0, integer(int(rel)))])) if rel.isdigit() else member(0, string(rel))
        return member(14, seq([(0, string(mol)), (1, integer(ord(chain))) if len(chain) == 1 else (1, None), (2, date if rel else None), (3, string(chain) if chain else None)]))
    if kind == "gnl":
        db, tag = x.split("|")
        return member(10, seq([(0, string(db)), (1, member(0, integer(int(tag[1:]))) if tag[0] == "#" else member(1, string(tag)))]))
    if kind == "gi":
        return member(11, integer(int(x)))
    acc, _, version = x.partition(".")
    return member(KINDS[kind], seq([(1, string(acc)), (3, integer(int(version)) if version else None)]))


def keys(node):
    """how the id is found in the entries"""
    i, v = choice(node)
    if i == 11:
        return [str(number(v))]
    if i == 14:
        m = members(v)
        return [m[0][1].decode().upper() + "|" + (m[3][1].decode() if 3 in m else chr(number(m[1])) if 1 in m else "")]
    if i == 10:
        m = members(v)
        tag = choice(m[1])
        return [m[0][1].decode().lower() + "|" + (str(number(tag[1])) if tag[0] == 0 else tag[1][1].decode())]
    if i in KINDS.values():
        m = members(v)
        acc = m[1][1].decode() if 1 in m else ""
        return [f"{acc}.{number(m[3])}"] if 3 in m else [acc]
    return []


class Blob:
    """`ids`: of each sequence of the entry; `info`: [(length, mol, taxid)] of them; `text`: the entry"""
    count = 0

    def __init__(self, ids, info, text, state=0, error=None, pack=None, split=None, external=(), resolve_error=None):
        Blob.count += 1
        self.ids, self.info, self.text, self.state, self.error, self.pack, self.external = ids, info, text, state, error, pack, external
        self.sat, self.sub_sat, self.key, self.version = 4, 0, 7000 + Blob.count, 100 + Blob.count
        self.split = split  # (skeleton in the split info, chunk infos, {chunk: text})
        self.resolve_error = resolve_error

    def make(self):
        self.data = asn.binary(self.text, "seqset/seqset.asn")
        if self.split:
            self.within, self.split_info, self.chunks = self.split
            self.split_info = asn.binary(self.split_info, "seqsplit/seqsplit.asn")
            self.chunks = {k: asn.binary(v, "seqsplit/seqsplit.asn") for k, v in self.chunks.items()}

    def gi(self, i):
        return next((int(x[3:]) for x in self.ids[i] if x.startswith("gi|")), 0)

    def ext_feat(self):
        """the kind of annotations for ID1"""
        return self.sub_sat or 8

    def id(self):
        return seq([(0, integer(self.sat)), (1, integer(self.sub_sat) if self.sub_sat else None), (2, integer(self.key)), (3, integer(self.version))])


def nlmzip(d):
    """the format of `CNlmZipReader`: compressed blocks with their sizes"""
    r = b"ZIP\0"
    bad = d[:4] == b"BAD!"
    d = d[4:] if bad else d
    for i in range(0, len(d), 40000):
        part = d[i:i + 40000]
        z = gzip.compress(part, mtime=0) if bad else zlib.compress(part)
        r += len(z).to_bytes(4, "big") + len(part).to_bytes(4, "big") + z
    return r


def data(b, data_type, pack):
    code = 0
    if pack == "gzip":
        b, code = zlib.compress(b), 1
    elif pack == "gzip header":
        b, code = gzip.compress(b, mtime=0), 1
    elif pack == "nlmzip":
        b, code = nlmzip(b), 2
    elif pack == "nlmzip bad":
        b, code = nlmzip(b"BAD!" + b), 2
    pieces = [value(4, b[i:i + 10007]) for i in range(0, len(b), 10007)]
    return seq([(0, integer(data_type) if data_type else None), (2, integer(code) if code else None), (3, seqof(pieces))])


def error(severity, message, delay=None):
    return seqof([seq([(0, enum(severity)), (1, integer(delay) if delay is not None else None), (2, string(message))])])


class Server:
    def __init__(self, blobs, fault=None):
        """`fault(n, text)` for the nth packet: None, the bytes of another reply, "drop" (closes the connection), "partial" (after a part of the reply), "wait",
        or ("error", severity, message, delay) for an error in place of the reply"""
        self.blobs, self.fault, self.log, self.packets, self.connections = blobs, fault, [], 0, 0
        self.index = {}
        for blob in blobs:
            for i, ids in enumerate(blob.ids):
                for id in ids:
                    x = keys(parse(sid(id)))[0]
                    self.index.setdefault(x, []).append((blob, i))
                    if "." in x:
                        self.index.setdefault(x.split(".")[0], []).append((blob, i))
        self.lock = threading.Lock()
        self.socket = socket.create_server(("127.0.0.1", 0), backlog=64)
        self.port = self.socket.getsockname()[1]
        threading.Thread(target=self.accept, daemon=True).start()

    def accept(self):
        while True:
            try:
                s = self.socket.accept()[0]
            except OSError:
                return
            threading.Thread(target=self.serve, args=(s,), daemon=True).start()

    def close(self):
        self.socket.close()

    def serve(self, s):
        with self.lock:
            self.connections += 1
        s.settimeout(120)
        with s:
            try:
                f = s.makefile("rb")
                first = f.peek(1)[:1]
                if first == b"P":
                    while self.http(s, f):
                        pass
                else:
                    buffer = b""
                    while part := f.read1(65536):
                        buffer += part
                        try:
                            node = parse(buffer)
                        except IndexError:
                            continue
                        buffer = buffer[node[3]:]
                        reply, close = self.packet(node)
                        s.sendall(reply)
                        if close:
                            return
            except (OSError, ValueError):
                pass

    def http(self, s, f):
        line = f.readline()
        if not line:
            return False
        headers = {}
        while (x := f.readline().strip()):
            k, _, v = x.decode("latin-1").partition(":")
            headers[k.lower()] = v.strip()
        if "chunked" in headers.get("transfer-encoding", ""):
            body = b""
            while n := int(f.readline().split(b";")[0], 16):
                body += f.read(n)
                f.readline()
            f.readline()
        else:
            body = f.read(int(headers.get("content-length", 0)))
        reply, close = b"", False
        p = 0
        while p < len(body):
            node = parse(body[p:])
            p += node[3]
            r, c = self.packet(node)
            reply, close = reply + r, close or c
        if close and not reply:
            return False
        head = f"HTTP/1.1 200 OK\r\nContent-Type: x-ncbi-data/x-asn-binary\r\nContent-Length: {len(reply)}\r\n\r\n"
        s.sendall(head.encode() + reply)
        return not close

    def packet(self, node):
        text = show(node)
        init = "2:0:NULL" in text.replace(" ", "") and len(node[1]) == 1
        with self.lock:
            self.log.append(re.sub(r"(0:'(?:log:ncbi_phid|session_id)' 1:)\{'[^']*'\}", r"\1X", text))
            self.packets += not init
            n = 0 if init else self.packets
        fault = self.fault and self.fault(n, text)
        if fault == "drop":
            return b"", True
        if isinstance(fault, bytes):
            return fault, False
        if node[0] >= 0xA0:
            r = self.id1(*choice(node))
            return (r[:len(r) // 2], True) if fault == "partial" else (r, False)
        replies = []
        for request in node[1]:
            m = members(request)
            number_ = number(m[0]) if 0 in m else None
            kind, content = choice(self.request_choice(request))
            out = list(self.answer(kind, content)) if not isinstance(fault, tuple) else [(member(1, NULL), error(*fault[1:]))]
            for i, (reply, err) in enumerate(out):
                replies.append(seq([(0, integer(number_) if number_ is not None else None), (2, err), (3, NULL if i == len(out) - 1 else None), (4, reply)]))
        r = b"".join(replies)
        return (r[:len(r) // 2], True) if fault == "partial" else (r, False)

    def id1(self, kind, content):
        """the reply to an ID1server-request"""
        every = self.blobs + [b for x in self.blobs for b, _ in x.external]
        if kind == 1:
            found = self.find(content)
            if found and found[0][0].resolve_error:
                return member(1, integer(2))
            if not found:
                return member(2, integer(0))
            return member(2, integer(found[0][0].gi(found[0][1])))
        if kind == 4:
            found = self.index.get(str(number(content)))
            return member(7, setof([sid(x) for x in found[0][0].ids[found[0][1]]])) if found else member(1, integer(10))
        if kind not in (8, 9):
            return member(1, integer(3))
        m = members(content)
        gi = number(m[1])
        sat = m[3][1].decode() if 3 in m else ""
        if sat.startswith("ANNOT:"):
            main = self.index.get(str(gi))
            blob = next((b for b, _ in (main[0][0].external if main else ()) if b.ext_feat() == int(sat[6:])), None)
        elif sat:
            blob = next((b for b in every if (b.sat, b.key) == (int(sat), number(m[2]))), None)
        else:
            blob = self.index.get(str(gi), [[None]])[0][0]
        if not blob:
            return member(1, integer(10))
        if blob.error and blob.error[0] == 2:
            return member(1, integer(blob.key % 2 + 100))
        ext_feat = sum(b.ext_feat() for b, _ in blob.external)
        info = seq([(0, integer(gi)), (1, integer(blob.sat)), (2, integer(blob.key)), (3, string("NCBI")), (4, integer({2: 1, 1: 4}.get(blob.state, 0))), (5, integer(int(blob.state == 5))),
                    (6, integer(int(blob.state == 4))), (7, integer(-blob.version if blob.state == 3 else blob.version)), (9, integer(ext_feat) if ext_feat else None)])
        return member(11, info) if kind == 9 else member(10, seq([(0, info), (1, blob.data if blob.state != 4 else None)]))

    @staticmethod
    def request_choice(request):
        return next(c[0] for t, c, _, _ in request[1] if t == 0xA2)

    def raw(self, node):
        """the bytes of a part of a request"""
        tag, content = node[:2]
        if isinstance(content, list):
            inner = b"".join(map(self.raw, content))
            return (member(tag - 0xA0, inner) if tag >= 0xA0 else bytes([tag, 128]) + inner + b"\0\0")
        return value(tag, content)

    def find(self, seq_id):
        return next((self.index[k] for k in keys(seq_id) if k in self.index), [])

    def answer(self, kind, content):
        if kind == 0:
            yield member(0, NULL), None
        elif kind == 2:
            yield self.seq_id(content)
        elif kind == 3:
            yield from self.blob_ids(content)[0]
        elif kind == 4:
            what = choice(members(content)[0])
            if what[0] == 0:
                yield from self.blob(what[1])
                return
            resolve = members(what[1])
            replies, found = self.blob_ids(resolve[0])
            yield from replies
            exclude = [show(x) for x in resolve[1][1]] if 1 in resolve else []
            for blob in found:
                if show(parse(blob.id())) not in exclude:
                    yield from self.blob(parse(blob.id()))
        elif kind == 6:
            m = members(content)
            blob = self.by_id(m[0])
            for chunk in m[1][1]:
                n = number(chunk)
                yield member(9, seq([(0, blob.id()), (1, integer(n)), (2, data(blob.chunks[n], 3, blob.pack))])), None
        else:
            yield member(1, NULL), error(7, "unsupported command")

    def seq_id(self, content):
        m = members(content)
        what = number(m[1]) if 1 in m else 0
        found = self.find(choice(m[0])[1])
        if not found:
            return member(3, seq([(0, self.raw(content)), (2, NULL)])), error(5, "no data")
        blob, i = found[0]
        length, mol, taxid = blob.info[i]
        ids = blob.ids[i]
        if what in (0, 127):
            r = [sid(x) for x in ids]
        elif what == 1:
            r = [sid(x) for x in ids if x.startswith("gi|")]
        elif what == 2:
            r = [sid(x) for x in ids if not x.startswith("gi|")]
        else:
            r = []
            for bit, name, x in (256, "TAXID", taxid), (1024, "LENGTH", length), (2048, "TYPE", mol):
                if what & bit:
                    r.append(member(10, seq([(0, string(name)), (1, member(0, integer(x)))])))
        return member(3, seq([(0, self.raw(content)), (1, seqof(r)), (2, NULL)])), None

    def blob_ids(self, content):
        seq_id = choice(members(members(content)[0])[0])[1]
        found = self.find(seq_id)
        id = self.raw(seq_id)
        if not found:
            return [(member(1, NULL), error(5, "no data"))], []
        if found[0][0].resolve_error:
            return [(member(1, NULL), error(*found[0][0].resolve_error))], []
        r, blobs = [], []
        all_ = [(b, None) for b, _ in found[:1]] + [(b, a) for b, a in found[0][0].external]
        for i, (blob, annot) in enumerate(all_):
            r.append((member(4, seq([(0, id), (1, blob.id()), (2, integer(1) if blob.split else None), (3, seqof([annot]) if annot else None),
                                     (4, NULL if i == len(all_) - 1 else None), (5, integer(blob.state) if blob.state else None)])), None))
            if not annot:
                blobs.append(blob)
        return r, blobs

    def by_id(self, node):
        key = number(members(node)[2])
        every = self.blobs + [b for x in self.blobs for b, _ in x.external]
        return next((b for b in every if b.key == key), None)

    def blob(self, node):
        blob = self.by_id(node)
        state = integer(blob.state) if blob.state else None
        if blob.error:
            yield member(6, seq([(0, blob.id()), (3, state)])), error(*blob.error)
        elif blob.split:
            if not blob.within:
                yield member(6, seq([(0, blob.id()), (1, integer(1)), (2, data(blob.data, 0, blob.pack)), (3, state)])), None
            yield member(8, seq([(0, blob.id()), (1, integer(1)), (2, data(blob.split_info, 2, blob.pack)), (3, state)])), None
        else:
            yield member(6, seq([(0, blob.id()), (2, data(blob.data, 0, blob.pack)), (3, state)])), None


def fasta(name):
    r = []
    for part in open(name).read().split(">")[1:]:
        title, _, s = part.partition("\n")
        r.append((title, s.replace("\n", "")))
    return r


def ids_text(ids):
    names = dict(gb="genbank", emb="embl", sp="swissprot", ref="other", tpg="tpg")
    r = []
    for x in ids:
        kind, id = x.split("|", 1)
        if kind == "gnl":
            db, tag = id.split("|")
            r.append(f'general {{ db "{db}", tag ' + (f"id {tag[1:]} }}" if tag[0] == "#" else f'str "{tag}" }}'))
            continue
        if kind == "pdb":
            mol, chain, rel = id.split("|")
            r.append(f'pdb {{ mol "{mol}"' + (f", chain {ord(chain)}" if len(chain) == 1 else "") + (f", rel std {{ year {rel} }}" if rel.isdigit() else f', rel str "{rel}"' if rel else "") +
                     (f', chain-id "{chain}"' if chain else "") + " }")
            continue
        acc, _, v = id.strip("|").partition(".")
        r.append(f"gi {id}" if kind == "gi" else f'{names[kind]} {{ accession "{acc}", version {v} }}')
    return "{ " + ", ".join(r) + " }"


def source(name, taxid, code=1):
    return f'source {{ genome genomic, org {{ taxname "{name}", db {{ {{ db "taxon", tag id {taxid} }} }}, orgname {{ gcode {code}, mgcode 2 }} }} }}'


def bioseq(ids, inst, descr=(), annot=""):
    descr = f"descr {{ {', '.join(descr)} }}, " if descr else ""
    return f"{{ id {ids_text(ids)}, {descr}inst {inst}{annot} }}"


def raw(s, mol, repr_="raw", more=""):
    kind = "iupacaa" if mol == "aa" else "iupacna"
    return f'{{ repr {repr_}, mol {mol}, length {len(s)}{more}, seq-data {kind} "{s}" }}'


def loc_id(id):
    return ids_text([id])[2:-2]


def blobs(work):
    """the entries by name"""
    r = random.Random(11)
    prot, nucl = [x[1] for x in fasta(work + "/db/p.fa")], [x[1] for x in fasta(work + "/db/n.fa")]
    hs, mt = source("Homo sapiens", 9606), source("Mycoplasma genitalium", 2097, 4)
    B = {}
    entry = lambda s: "Seq-entry ::= " + s

    def simple(name, n, s, mol, src=hs, taxid=9606, **kw):
        kind = "ref|N" + ("P" if mol == "aa" else "M") + f"_{n}.2"
        ids = [kind, f"gi|{n}"]
        B[name] = Blob([ids], [(len(s), 3 if mol == "aa" else 1, taxid)], entry("seq " + bioseq(ids, raw(s, mol), [f'title "entry {name}"', src])), **kw)

    simple("nuc", 500001, nucl[0], "dna")
    simple("nuc2", 500002, nucl[7], "dna", pack="gzip")
    simple("nuc4", 500003, nucl[1], "dna", mt, 2097)
    simple("prot", 600001, prot[0], "aa")
    simple("prot2", 600002, prot[7], "aa", pack="gzip")
    simple("prot3", 600003, prot[9], "aa", pack="nlmzip")
    simple("dead", 600010, prot[3], "aa", state=3)
    simple("suppressed", 600011, prot[4], "aa", state=2)
    simple("replaced", 600012, prot[5], "aa", state=1)
    simple("withdrawn", 600013, prot[5], "aa", state=5, error=(6, "Blob is withdrawn"))
    simple("protected", 600014, prot[5], "aa", state=4, error=(6, "Blob is restricted"))
    simple("failing", 600015, prot[5], "aa", error=(2, "something went wrong", 0))
    simple("hidden", 600016, prot[5], "aa", resolve_error=(6, "restricted sequence"))
    simple("warned", 600017, prot[6], "aa")
    simple("badzip", 600018, prot[6], "aa", pack="gzip header")
    simple("badnlmzip", 600019, prot[6], "aa", pack="nlmzip bad")

    # ids that match others without being equal
    for i, x in enumerate(("pdb|1ABC|A|", "pdb|1ABC|B|1999", "pdb|1ABC|a|x", "pdb|1ABC||", "pdb|2XYZ|AA|", "pdb|2xyz|C|2001", "gnl|Db|77", "gnl|dB|#78", "gnl|db|A79b")):
        ids = [x, f"gi|{600030 + i}"]
        B[f"other id {i}"] = Blob([ids], [(len(prot[i]), 3, 9606)], entry("seq " + bioseq(ids, raw(prot[i], "aa"), [f'title "entry {i}"', hs])))

    # a gene with its product, without titles
    cds = nucl[4]
    ids_n, ids_p = ["gb|AB500004.1", "gi|500004"], ["gb|BAA50004.1", "gi|600004"]
    whole = "CCATTGACCA" + cds + "TAATTGACAGGT"
    feat = (f', annot {{ {{ data ftable {{ {{ data cdregion {{ frame one, code {{ id 1 }} }}, product whole {loc_id(ids_p[0])}, '
            f'location int {{ from 10, to {len(cds) + 12}, strand plus, id {loc_id(ids_n[0])} }} }} }} }} }}')
    pfeat = (f', annot {{ {{ data ftable {{ {{ data prot {{ name {{ "imaginary kinase" }} }}, location int {{ from 0, to {len(prot[4]) - 1}, '
             f'id {loc_id(ids_p[0])} }} }} }} }} }}')
    members_ = [("seq " + bioseq(ids_n, raw(whole, "dna"), ["molinfo { biomol genomic }"])),
                ("seq " + bioseq(ids_p, raw(prot[4], "aa"), ["molinfo { biomol peptide, tech concept-trans }"], pfeat))]
    B["set"] = Blob([ids_n, ids_p], [(len(whole), 1, 9606), (len(prot[4]), 3, 9606)],
                    entry(f"set {{ class nuc-prot, descr {{ {hs} }}, seq-set {{ {', '.join(members_)} }}{feat} }}"))

    # a contig of other entries
    pieces = [("ref|NM_500001.2", 20, len(nucl[0]) - 1, "plus"), (None, 100), ("gi|500002", 0, 299, "minus"), (None, 50, "lit"), ("ref|NM_500003.2", 0, 199, "plus")]
    parts, n = [], 0
    for x in pieces:
        if x[0]:
            parts.append(f"loc int {{ from {x[1]}, to {x[2]}, strand {x[3]}, id {loc_id(x[0])} }}")
            n += x[2] - x[1] + 1
        else:
            lit = "" if len(x) == 2 else ', seq-data iupacna "' + "ACGTC" * 10 + '"'
            parts.append(f"literal {{ length {x[1]}{lit} }}")
            n += x[1]
    ids = ["ref|NT_500010.1", "gi|500010"]
    B["contig"] = Blob([ids], [(n, 1, 9606)], entry("seq " + bioseq(ids, f"{{ repr delta, mol dna, length {n}, ext delta {{ {', '.join(parts)} }} }}", ['title "a contig"', hs])))
    ids = ["ref|NT_500011.1", "gi|500011"]
    lost = f"loc int {{ from 0, to 99, id other {{ accession \"NM_999999\", version 1 }} }}, literal {{ length 200, seq-data iupacna \"{nucl[0][:200]}\" }}"
    B["lost"] = Blob([ids], [(300, 1, 9606)], entry("seq " + bioseq(ids, f"{{ repr delta, mol dna, length 300, ext delta {{ {lost} }} }}", ['title "a contig with a part that is lost"'])))

    # split entries
    def split(name, n, s, mol, within, pack=None, order=False, gap=()):
        ids = [f"ref|N{'P' if mol == 'aa' else 'M'}_{n}.1", f"gi|{n}"]
        acc = loc_id(ids[0])
        kind = "iupacaa" if mol == "aa" else "iupacna"
        half = len(s) // 2 // 4 * 4
        gaps = f"delta {{ literal {{ length {half} }}, literal {{ length {len(s) - half} }} }}"
        skeleton = "seq " + bioseq(ids, f"{{ repr delta, mol {mol}, length {len(s)}, ext {gaps} }}", ["molinfo { biomol peptide }"] if mol == "aa" else [])
        seqs = f"bioseqs {{ gi {n} }}"
        places = [("seq-data gi-interval", f"{{ gi {n}, start 0, length {half} }}"), ("seq-data seq-id-interval", f"{{ seq-id {acc}, start {half}, length {len(s) - half} }}")]
        chunks = [f"{{ id {i + 1}, content {{ {a} {b} }} }}" for i, (a, b) in enumerate(places)]
        # titles and sources
        chunks.append(f"{{ id 3, content {{ seq-descr {{ type-mask {1 << 5 | 1 << 23}, {seqs} }} }} }}")
        chunks.append(f"{{ id 4, content {{ seq-annot {{ feat {{ {{ type 5 }} }}, seq-loc whole-gi {n} }}, seq-annot-place {{ {seqs} }} }} }}")
        info = f"ID2S-Split-Info ::= {{ bioseqs-info {{ }}, chunks {{ {', '.join(chunks)} }}" + (f", skeleton {skeleton}" if within else "") + " }"
        d = lambda text: "ID2S-Chunk ::= { data { { id gi " + str(n) + ", " + text + " } } }"
        lit = lambda start, x: f'seq-data {{ {{ start {start}, data {{ {{ length {len(x)}, seq-data {kind} "{x}" }} }} }} }}'
        if gap:
            # pieces whose data says that they are gaps, and with "whole" a sequence that isn't in pieces
            real = lit
            lit = lambda start, x: f'seq-data {{ {{ start {start}, data {{ {{ length {len(x)}, seq-data gap {{ type unknown }} }} }} }} }}' if start in gap else real(start, x)
        c = {1: d(lit(0, s[:half])), 2: d(lit(half, s[half:])), 3: d(f'descr {{ title "entry {name} in pieces", {hs} }}'),
             4: d(f'annots {{ {{ data ftable {{ {{ data region "somewhere", location int {{ from 5, to 20, id {acc} }} }} }} }} }}')}
        B[name] = Blob([ids], [(len(s), 3 if mol == "aa" else 1, 9606)], entry(skeleton), split=(within, info, c), pack=pack)

    split("splitprot", 600020, prot[0], "aa", True)
    split("splitprot2", 600021, prot[7], "aa", False, "gzip")
    split("splitnuc", 500020, nucl[0], "dna", False)
    split("splitnuc2", 500021, nucl[7], "dna", True, "nlmzip")
    for i, gap in enumerate([(0,), (1,), (0, 1)]):
        half = len(nucl[i]) // 2 // 4 * 4
        split(f"splitgap{i}", 500022 + i, nucl[i], "dna", False, gap=[x * half for x in gap])
        half = len(prot[i]) // 2 // 4 * 4
        split(f"splitgapprot{i}", 600022 + i, prot[i], "aa", True, gap=[x * half for x in gap])

    # a set with its sequences in a chunk
    ids_n, ids_p = ["gb|AB500030.1", "gi|500030"], ["gb|BAA50030.1", "gi|600030"]
    first = "seq " + bioseq(ids_n, raw(nucl[8], "dna"), ['title "first of a set in pieces"'])
    info = ("ID2S-Split-Info ::= { chunks { { id 5, content { bioseq-place { { bioseq-set 1, seq-ids { gi 600030, seq-id " + loc_id(ids_p[0]) + " } } } } } }, "
            f"skeleton set {{ id id 1, class nuc-prot, descr {{ {hs} }}, seq-set {{ {first} }} }} }}")
    chunk = "ID2S-Chunk ::= { data { { id bioseq-set 1, bioseqs { " + bioseq(ids_p, raw(prot[8], "aa"), ['title "second of a set in pieces"']) + " } } } }"
    B["splitset"] = Blob([ids_n, ids_p], [(len(nucl[8]), 1, 9606), (len(prot[8]), 3, 9606)], entry("seq " + bioseq(ids_n, raw(nucl[8], "dna"))), split=(True, info, {5: chunk}))

    # a contig of a WGS project, whose master has the title and more
    ids = ["gb|ABCD01000000.1", "gi|700000"]
    user = 'user { type str "DBLink", data { { label str "BioProject", num 1, data strs { "PRJNA1" } } } }'
    B["master"] = Blob([ids], [(3, 1, 9606)], entry("seq " + bioseq(ids, "{ repr virtual, mol dna, length 3 }", ['title "imaginary project, whole genome shotgun"', hs, user, "molinfo { biomol genomic, tech wgs }"])))
    ids = ["gb|ABCD01000005.1", "gi|700005"]
    B["wgs"] = Blob([ids], [(len(nucl[9]), 1, 9606)], entry("seq " + bioseq(ids, raw(nucl[9], "dna"), ["molinfo { biomol genomic, tech wgs }"])))
    B["scaffold"] = Blob([["gb|ABCD01S000007.1", "gi|700007"]], [(len(nucl[10]), 1, 9606)], entry("seq " + bioseq(["gb|ABCD01S000007.1", "gi|700007"], raw(nucl[10], "dna"))))

    # an entry with annotations in another
    ids = ["ref|NM_500040.1", "gi|500040"]
    annot = Blob([], [], entry("set { seq-set { }, annot { { data ftable { { data region \"from outside\", location int { from 1, to 30, id gi 500040 } } } } } }"))
    about = seq([(3, setof([seq([(0, integer(5))])])), (4, member(0, integer(500040)))])
    B["external"] = Blob([ids], [(len(nucl[11]), 1, 9606)], entry("seq " + bioseq(ids, raw(nucl[11], "dna"), ['title "with annotations elsewhere"'])), external=[(annot, about)])

    # sequences without titles, with variations in another entry
    more = []
    for k, pack in enumerate((None, "gzip", "nlmzip", None)):
        gi = 500060 + k
        ids = [f"ref|NM_{gi}.1", f"gi|{gi}"]
        loc = lambda a, b: f"location int {{ from {a}, to {b}, strand plus, id gi {gi} }}"
        feats = (f', annot {{ {{ data ftable {{ {{ data gene {{ locus "geneV{k}" }}, {loc(0, 299)} }}, '
                 f'{{ data cdregion {{ frame one, code {{ id 1 }} }}, product whole gi 600001, {loc(3, 200)} }} }} }} }}')
        snps = [f'{{ data imp {{ key "variation" }}, location pnt {{ point {r.randrange(300)}, strand plus, id gi {gi}, fuzz lim tr }}, qual {{ {{ qual "replace", val "{x}" }}, {{ qual "replace", val "G" }} }}, '
                f'dbxref {{ {{ db "dbSNP", tag id {r.randrange(10**6)} }} }} }}' for x in "ACT" * 10]
        # one that isn't simple
        snps.append(f'{{ data gene {{ locus "another" }}, {loc(5, 50)} }}' if k == 3 else f'{{ data comment NULL, {loc(5, 50)} }}')
        annot2 = Blob([], [], entry(f'set {{ seq-set {{ }}, annot {{ {{ desc {{ name "SNP" }}, data ftable {{ {", ".join(snps)} }} }} }} }}'), pack=pack)
        annot2.sat, annot2.sub_sat, annot2.key = 26, 1, gi
        more.append(annot2)
        about = seq([(3, setof([seq([(0, integer(8))])])), (4, member(0, integer(gi)))])
        B[f"variations{k}"] = Blob([ids], [(300, 1, 9606)], entry("seq " + bioseq(ids, raw(nucl[12 + k][:300], "dna"), ["molinfo { biomol mRNA }", hs], feats)), external=[(annot2, about)])

    # a long one
    s = "".join(r.choice("ACGT") for _ in range(120000))
    s = s[:60000] + nucl[2] + s[60000:]
    simple("long", 500050, s, "dna", pack="gzip")

    every = list(B.values()) + [annot] + more
    with ThreadPoolExecutor(8) as pool:
        list(pool.map(Blob.make, every))
    return B
