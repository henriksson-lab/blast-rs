"""A stand-in for NCBI's service "blast4", for tests on this machine only: it never searches anything, but sends replies that were
prepared before, and keeps the requests.

server.py <directory> <directory with NCBI's programs>     prints the ports it listens on: for HTTP, and for HTTPS

The path of a request is /<case>/<side>/anything. The replies are in <directory>/<case>/<choice>.<n>.bin, where <choice> is the kind of
request, and n counts the requests of this kind from 1; the last one is sent again if there are no more. A reply that starts with "HTTP/"
is sent as it is, with its own headers. The requests are saved as <directory>/<case>/<side>.<k>.<choice>.req, with their HTTP headers in
the file <directory>/<case>/<side>.<k>.head. If there is no reply, questions about databases and their sequences are answered with what
is in the BLAST databases of <directory>/db.

The server for HTTPS is NCBI's dispatcher too. It finds the case and side in the header X-Case, as programs always ask for the same path.
The answer has the lines of the file <directory>/<case>/dispatcher.txt, where @HTTP and @HTTPS stand for the two servers.
"""
import collections, functools, os, re, ssl, subprocess, sys, threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import asn

PORTS = {}
CHOICES = ("finish-params get-databases get-matrices get-parameters get-paramsets get-programs get-search-results get-sequences queue-search "
           "get-request-info get-sequence-parts get-windowmasked-taxids get-protocol-info get-search-info get-databases-ex").split()


def length(d, p):
    n = d[p]
    if n < 0x80:
        return n, p + 1
    if n == 0x80:
        return None, p + 1
    k = n & 0x7F
    return int.from_bytes(d[p + 1:p + 1 + k], "big"), p + 1 + k


def skip(d, p):
    """the end of the value at p"""
    p += 1
    while d[p - 1] & 0x1F == 0x1F and d[p] & 0x80:
        p += 1
    if d[p - 1] & 0x1F == 0x1F:
        p += 1
    n, p = length(d, p)
    if n is not None:
        return p + n
    while d[p:p + 2] != b"\0\0":
        p = skip(d, p)
    return p + 2


def choice(d):
    """the kind of a Blast4-request in binary ASN.1"""
    n, p = length(d, 1)
    while d[p] & 0x1F != 1:  # up to the member "body"
        p = skip(d, p)
    n, p = length(d, p + 1)
    return CHOICES[d[p] & 0x1F]


DATABASES = {("pdb", "protein"): 1, ("ndb", "nucleotide"): 1, ("igp", "protein"): 1, ("ign", "nucleotide"): 1}
IDS = re.compile(r'(?:accession|str) "([^"]*)"(?:,\s*version (\d+))?|gi (\d+)')


def database_info(name, kind):
    n, total = (int(x.replace(",", "")) for x in database(name, kind))
    return (f'{{ database {{ name "{name}", type {kind} }}, description "all of {name}", last-updated "12/29/2026 13:05:09", '
            f'total-length {total}, num-sequences {n}, seqtech standard, taxid 0 }}')


def blastdbcmd(name, kind, args):
    cmd = [asn.NCBI + "/blastdbcmd", "-db", f"{sys.argv[1]}/db/{name}", "-dbtype", "prot" if kind == "protein" else "nucl"] + args
    return subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True).stdout.decode("latin-1")


@functools.lru_cache(None)
def sequences(name, kind):
    """the residues and the Bioseqs of a database by accession"""
    residues = dict(line.split() for line in blastdbcmd(name, kind, ["-entry", "all", "-outfmt", "%a %s"]).splitlines())
    bioseqs = blastdbcmd(name, kind, ["-entry", "all", "-outfmt", "%b"]).split("Bioseq ::= ")[1:]
    return residues, dict(zip(residues, bioseqs))


@functools.lru_cache(None)
def database(name, kind):
    return re.search(r"([\d,]+) sequences; ([\d,]+) total", blastdbcmd(name, kind, ["-info"])).groups()


def answer(kind, data):
    if kind == "get-databases":
        return "Blast4-reply ::= { body get-databases { " + ", ".join(database_info(*x) for x in DATABASES) + " } }"
    text = asn.text(data)
    if kind == "get-databases-ex":
        names = re.search(r'"DBNAME",\s*value string "([^"]*)"', text).group(1).split()
        dbtype = "protein" if re.search(r'"DBTYPE",\s*value string "prot"', text) else "nucleotide"
        return "Blast4-reply ::= { body get-databases-ex { " + ", ".join(database_info(n, dbtype) for n in names if (n, dbtype) in DATABASES) + " } }"
    if kind not in ("get-sequences", "get-sequence-parts"):
        return None
    name, dbtype = re.search(r'database {\s*name "([^"]*)",\s*type (\w+)', text).groups()
    ids = [a + ("." + v if v else "") if a else g for a, v, g in IDS.findall(text[text.index("seq-"):])]
    found, errors = [], []
    ranges = re.findall(r"from (\d+),\s*to (\d+)", text)
    for i, x in enumerate(ids):
        out = sequences(name, dbtype)[kind == "get-sequences"].get(x)
        if not out:
            errors.append(f'{{ code internal-error, message "Failed to fetch sequence: [{x}]" }}')
        elif kind == "get-sequences":
            out = out[out.index("{"):]
            found.append(re.sub(r",\s*seq-data \w+ '[^']*'H", "", out) if "skip-seq-data TRUE" in text else out)
        else:
            s = out[int(ranges[i][0]):int(ranges[i][1])]
            if dbtype == "protein":
                s = "ncbistdaa '" + "".join("%02X" % "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ".index(c) for c in s)
            else:
                s = "ncbi4na '" + "".join("%X" % "-ACMGRSVTWYHKDBN".index(c) for c in s) + "0" * (len(s) % 2)
            seq_id = re.findall(r"id (\w+ {[^}]*}|gi \d+)", text)[i]
            found.append(f"{{ id {seq_id}, data {s}'H }}")
    errors = "errors { " + ", ".join(errors) + " }, " if errors else ""
    return "Blast4-reply ::= { " + errors + f"body {kind} {{ " + ", ".join(found) + " } }"


class Handler(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"
    counts = collections.Counter()
    lock = threading.Lock()

    def log_message(self, *args):
        pass

    def body(self):
        if "chunked" in self.headers.get("Transfer-Encoding", ""):
            data = b""
            while n := int(self.rfile.readline().split(b";")[0], 16):
                data += self.rfile.read(n)
                self.rfile.readline()
            self.rfile.readline()
            return data
        return self.rfile.read(int(self.headers.get("Content-Length", 0)))

    def do_POST(self):
        try:
            self.x_post()
        except BrokenPipeError:
            pass

    def x_post(self):
        data = self.body()
        if self.path.startswith("/Service/dispd.cgi"):
            case, side = self.headers["X-Case"].split("/")
            where = os.path.join(sys.argv[1], os.path.basename(case))
            with self.lock:
                self.counts[case, side, "dispd"] += 1
                k = self.counts[case, side, "dispd"]
            with open(f"{where}/{os.path.basename(side)}.dispatcher{k}.head", "w") as f:
                f.write(f"{self.requestline}\n{self.headers}")
            lines = open(where + "/dispatcher.txt").read()
            for name, port in sorted(PORTS.items(), reverse=True):
                lines = lines.replace(f"@{name}", f"127.0.0.1:{port}")
            lines = lines.replace("PATH", f"/{case}/{side}/blast4.cgi")
            self.wfile.write(lines.replace("\n", "\r\n").encode() + b"\r\n")
            self.close_connection = True
            return
        if self.path.count("/") < 3:
            self.send_error(404)
            return
        case, side = self.path.split("/")[1:3]
        where = os.path.join(sys.argv[1], os.path.basename(case))
        side = os.path.basename(side)
        try:
            kind = choice(data)
        except Exception:
            kind = "unknown"
        with self.lock:
            self.counts[case, side] += 1
            self.counts[case, side, kind] += 1
            k, n = self.counts[case, side], self.counts[case, side, kind]
        with open(f"{where}/{side}.{k}.{kind}.req", "wb") as f:
            f.write(data)
        with open(f"{where}/{side}.{k}.head", "w") as f:
            f.write(f"{self.requestline}\n{self.headers}")
        while n > 1 and not os.path.exists(f"{where}/{kind}.{n}.bin"):
            n -= 1
        try:
            reply = open(f"{where}/{kind}.{n}.bin", "rb").read()
        except OSError:
            try:
                reply = asn.binary(answer(kind, data))
            except Exception as e:
                with open(f"{where}/{side}.{k}.problem", "w") as f:
                    f.write(repr(e))
                self.send_error(404)
                return
        if reply.startswith(b"HTTP/"):
            self.wfile.write(reply)
            self.close_connection = True
            return
        self.send_response(200)
        self.send_header("Content-Type", "x-ncbi-data/x-asn-binary")
        self.send_header("Content-Length", str(len(reply)))
        self.end_headers()
        self.wfile.write(reply)

    def do_GET(self):
        self.do_POST()


class Server(ThreadingHTTPServer):
    daemon_threads = True
    request_queue_size = 128


class TLSServer(Server):
    def finish_request(self, request, address):
        context = ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER)
        context.load_cert_chain(sys.argv[1] + "/tls/server.pem", sys.argv[1] + "/tls/server.key")
        try:
            with context.wrap_socket(request, server_side=True) as s:
                self.RequestHandlerClass(s, address, self)
        except (ssl.SSLError, OSError):
            pass


def certificate():
    """a certificate for localhost, signed by an authority that is made for it"""
    d = sys.argv[1] + "/tls"
    if os.path.exists(d + "/server.pem"):
        return
    os.makedirs(d, exist_ok=True)
    with open(d + "/ext", "w") as f:
        f.write("basicConstraints=CA:FALSE\nsubjectAltName=DNS:localhost,IP:127.0.0.1\n")
    with open(d + "/conf", "w") as f:
        f.write("[req]\ndistinguished_name=dn\nx509_extensions=v3\n[dn]\n[v3]\nbasicConstraints=critical,CA:TRUE\nkeyUsage=keyCertSign\nsubjectKeyIdentifier=hash\n")
    run = lambda *a: subprocess.run(["/usr/bin/openssl", *a], cwd=d, check=True, capture_output=True, stdin=subprocess.DEVNULL)
    run("req", "-x509", "-newkey", "rsa:2048", "-nodes", "-keyout", "ca.key", "-out", "ca.pem", "-days", "3650", "-subj", "/CN=test authority", "-config", "conf")
    run("req", "-newkey", "rsa:2048", "-nodes", "-keyout", "server.key", "-out", "server.csr", "-subj", "/CN=localhost", "-config", "conf")
    run("x509", "-req", "-in", "server.csr", "-CA", "ca.pem", "-CAkey", "ca.key", "-CAcreateserial", "-out", "server.pem", "-days", "800", "-sha256", "-extfile", "ext")


if __name__ == "__main__":
    asn.NCBI = sys.argv[2]
    certificate()
    server = Server(("127.0.0.1", 0), Handler)
    secure = TLSServer(("127.0.0.1", 0), Handler)
    PORTS.update(HTTP=server.server_address[1], HTTPS=secure.server_address[1])
    for x in DATABASES:
        sequences(*x)
    print(*PORTS.values(), flush=True)
    threading.Thread(target=secure.serve_forever, daemon=True).start()
    server.serve_forever()
