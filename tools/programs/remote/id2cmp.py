"""Compares how NCBI's programs and these ones load sequences from GenBank, with the stand-in id2.py. No other machine is contacted: every
program runs in a sandbox that only allows connections to this one.

usage: id2cmp.py <directory with NCBI's programs> <directory with ours> <work directory> [filter]
The work directory has the databases that cmp.py makes. The requests, what is printed and the exit codes are compared.
"""
import collections, os, re, subprocess, sys, threading
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import asn, cases, id2

NCBI, OURS, WORK = map(os.path.abspath, sys.argv[1:4])
# programs that the first directory lacks
RELEASE = os.environ.get("RELEASE", "")
FILTER = sys.argv[4] if len(sys.argv) > 4 else ""
SANDBOX = "(version 1)(allow default)(deny network-outbound)(allow network-outbound (remote ip \"localhost:*\"))"
asn.NCBI = NCBI
ENV = {"PATH": "/usr/bin:/bin", "BLASTDB": WORK + "/db", "HOME": WORK + "/home", "NCBI_DONT_USE_NCBIRC": "1", "BLAST_USAGE_REPORT": "false",
       "CONN_LBSMD_DISABLE": "1", "CONN_DISPD_DISABLE": "1", "CONN_LOCAL_ENABLE": "1"}
GB = {"NCBI_CONFIG__BLAST__DATA_LOADERS": "genbank"}
P, N = WORK + "/db/pdb", WORK + "/db/ndb"


class Case:
    def __init__(self, program, args, ids=None, env=GB, fault=None, http=False, name=""):
        """`ids`: lines of the input file @IN@"""
        self.program, self.args, self.ids, self.env, self.fault, self.http, self.name = program, args.split(), ids, env, fault, http, name

    def __str__(self):
        return " ".join([self.name, self.program, " ".join(self.args).replace(WORK, "W"), repr(self.ids)[:80], "http" if self.http else "", str(self.env) if self.env is not GB else ""])


def nth(*faults):
    """these faults for the first packets, then none"""
    return lambda n, text: faults[n - 1] if 0 < n <= len(faults) else None


def archives():
    """archives of searches in databases of the server's entries, which are gone afterwards"""
    d = WORK + "/gbarch"
    if os.path.exists(d + "/done"):
        return
    subprocess.run(["rm", "-rf", d])
    os.makedirs(d)
    sh = lambda *cmd: subprocess.run(["/usr/bin/sandbox-exec", "-p", SANDBOX, NCBI + "/" + cmd[0], *cmd[1:]], stdin=subprocess.DEVNULL, capture_output=True, env=ENV, cwd=d, check=True)
    for kind, t in ("aa", "p"), ("na", "n"):
        with open(f"{d}/{t}.fa", "w") as f:
            for name, b in BLOBS.items():
                s = re.findall(f'seq-data iupac{kind} "([A-Z]+)"', b.text)
                if len(s) == len(b.ids) == 1 and not b.error and not b.split and not name.startswith("bad") and "repr raw" in b.text:
                    f.write(f">{b.ids[0][0] if b.ids[0][0].count('|') == 1 else b.ids[0][1]}\n{s[0]}\n".replace("AA79b", "A79b"))
        sh("makeblastdb", "-in", t + ".fa", "-dbtype", "prot" if t == "p" else "nucl", "-parse_seqids", "-out", "gone" + t, "-title", "a database that is gone")
    for program, q, t in ("blastp", "pq", "p"), ("blastn", "nq", "n"), ("tblastn", "pq", "n"):
        sh(program, "-query", f"{WORK}/db/{q}.fa", "-db", "gone" + t, "-outfmt", "11", "-out", program + ".asn")
    for f in os.listdir(d):
        if f.startswith("gone"):
            os.remove(f"{d}/{f}")
    open(d + "/done", "w").close()


def make_cases():
    r = []
    bn, bp = f"-query @IN@ -db {N}", f"-query @IN@ -db {P}"
    every_n = ["NM_500001.2", "gi|500002", "NM_500003", "ref|NM_500001|", "gb|AB500004.1|", "NT_500010.1", "gi|500020", "NM_500021", "AB500030.1", "ABCD01000005.1",
               "ABCD01S000007.1", "NM_500040.1", "500001"]
    every_p = ["NP_600001.2", "gi|600002", "NP_600003", "ref|NP_600001|", "gb|BAA50004.1|", "600020", "NP_600021.1", "BAA50030", "gi|600030", "NP_600010", "NP_600011",
               "gi|600012", "NP_600017.2"]
    bad = ["NP_600013", "NP_600014", "NP_600015", "NP_600016", "NP_600018", "NP_600019", "NP_777777.1", "gi|777777"]
    for x in every_n:
        r.append(Case("blastn", bn + " -outfmt 7", [x]))
    for x in every_p:
        r.append(Case("blastp", bp + " -outfmt 7", [x]))
    for x in bad:
        r.append(Case("blastp", bp + " -outfmt 7", [x]))
        r.append(Case("blastp", bp + " -outfmt 6", ["NP_600001", x, "NP_600002"]))
    r.append(Case("blastn", bn + " -outfmt 7", ["NT_500011.1"]))
    for fmt in ("0", "5", "6 std stitle qlen", "11", "15", "10", "17"):
        args = bn.split() + ["-outfmt", fmt]
        c = Case("blastn", "", every_n)
        c.args = args
        r.append(c)
    for fmt in ("0", "5", "11", "13", "16"):
        r.append(Case("blastp", bp + f" -outfmt {fmt}", every_p) if fmt not in ("13", "16") else Case("blastp", bp + f" -outfmt {fmt} -out @OUT@/x", every_p))
    r += [Case("blastn", bn + " -outfmt 0 -query_loc 11-250", [x]) for x in ("NM_500001", "gi|500020", "NT_500010", "NM_500050")]
    r += [Case("blastn", bn + " -outfmt 0 -strand minus -lcase_masking", every_n), Case("blastn", bn + " -outfmt 6 -task blastn -num_threads 4", every_n + ["gi|500050"])]
    r += [Case("blastx", bp + " -outfmt 0", ["NM_500001", "NM_500003", "gi|500021", "NT_500010.1"]), Case("blastx", bp + " -query_gencode 4 -outfmt 6", ["NM_500003.2"])]
    r += [Case("tblastn", bn + " -outfmt 0", every_p), Case("tblastx", bn + " -outfmt 6 -evalue 1e-10", ["NM_500001", "NM_500020", "NT_500010.1"])]
    r += [Case("psiblast", bp + " -num_iterations 2 -outfmt 0 -out_ascii_pssm @OUT@/pssm", ["NP_600001", "gi|600021"])]
    r += [Case("blastp", f"-query {WORK}/db/pq.fa -subject @IN@ -outfmt {f}", every_p) for f in ("0", "7", "5")]
    r += [Case("blastn", f"-query {WORK}/db/nq.fa -subject @IN@ -outfmt {f}", every_n) for f in ("0", "7", "5")]
    r += [Case("tblastn", f"-query {WORK}/db/pq.fa -subject @IN@ -outfmt 0", every_n), Case("blastp", "-query @IN@ -subject @IN@ -outfmt 7", ["NP_600001", "gi|600020"])]
    r += [Case("blastp", bp + " -outfmt 6", x) for x in (["600001", "", "600002 ", " NP_600003"], ["junk_id"], ["NP_600001", ">x", "MKKLLPTAAAGLLLLAAQPAMA", "gi|600002"], ["pdb|1ABC|A"], ["lcl|x"], ["-5"])]
    r += [Case(p, "-in @IN@ -infmt fasta", ["NP_600001", "gi|600020"]) for p in ("segmasker", "dustmasker")]
    # data in chunks that is a gap
    gap_n, gap_p = ["NM_500022", "NM_500023", "NM_500024"], ["NP_600022", "NP_600023", "NP_600024"]
    for x in gap_n:
        r += [Case("blastn", bn + f" -outfmt {f}", [x]) for f in ("0", "5", "7")]
        r += [Case("blastn", f"-query {WORK}/db/nq.fa -subject @IN@ -outfmt {f}", [x]) for f in ("0", "11")]
        r += [Case("blastn", bn + " -outfmt 0 -strand minus -query_loc 50-250", [x]), Case("blastx", bp + " -outfmt 0", [x])]
        r += [Case("windowmasker", "-mk_counts -infmt seqids -sformat ascii -in @IN@ -out @OUT@/counts" + more, [x]) for more in ("", " -exclude_ids @IN@.title -text_match true", " -checkdup true")]
    for x in gap_p:
        r += [Case("blastp", bp + f" -outfmt {f}", [x]) for f in ("0", "7", "13 -out @OUT@/x")]
        r += [Case("blastp", f"-query {WORK}/db/pq.fa -subject @IN@ -outfmt 0", [x]), Case("tblastn", bn + " -outfmt 6", [x])]
    r += [Case("blastn", bn + " -outfmt 6", gap_n + ["NM_500001"]), Case("blastp", bp + " -outfmt 6", gap_p + ["NP_600001"])]
    r += [Case("makeblastdb", "-in @IN@ -dbtype prot -out @OUT@/x", ["NP_600001", "gi|600020"])]
    # ids that match others without being equal
    other = ["pdb|1ABC|A", "pdb|1abc|A", "1ABC_A", "1abcA", "pdb|1ABC|B", "pdb|1ABC|a", "pdb|1ABC", "1ABC", "pdb|2XYZ|AA", "2XYZ_AA", "pdb|2XYZ|C", "2xyz_C",
             "gnl|Db|77", "gnl|DB|77", "gnl|Db|78", "gnl|db|A79b", "gnl|db|a79B", "gnl|db|077"] + [f"gi|{600030 + i}" for i in range(9)]
    r += [Case("blastp", bp + " -outfmt 0", [x]) for x in other] + [Case("blastp", f"-query {WORK}/db/pq.fa -subject @IN@ -outfmt 7", [x]) for x in other]
    r += [Case("blastp", bp + " -outfmt 6", x) for x in (other, other[::-1], ["pdb|1ABC|A", "gi|600030"], ["gi|600030", "pdb|1ABC|A"], ["gi|600031", "pdb|1ABC|B"], ["pdb|1ABC|B", "gi|600031"], ["gi|600037", "gnl|Db|78"])]
    # reports of archives whose database is gone: it isn't looked for in GenBank
    for program in "blastp", "blastn", "tblastn":
        r += [Case("blast_formatter", f"-archive {WORK}/gbarch/{program}.asn", env=e) for e in (GB, {}, {"NCBI_CONFIG__BLAST__DATA_LOADERS": "none"}, {"NCBI_CONFIG__BLAST__DATA_LOADERS": "blastdb,genbank"})]
    # the default is to look in "nr" or "nt", here or at NCBI, first
    r += [Case("blastp", bp + " -outfmt 6", ["NP_600001", "gi|600020"], env={}), Case("blastp", bp + " -outfmt 6", ["NP_100003.1", "NP_600001"], env={"NCBI_CONFIG__BLAST__DATA_LOADERS": "blastdb,genbank", "NCBI_CONFIG__BLAST__BLASTDB_PROT_DATA_LOADER": P}),
          Case("blastp", bp + " -outfmt 6", ["NP_600001"], env={"NCBI_CONFIG__BLAST__DATA_LOADERS": "none"}), Case("blastp", bp + " -outfmt 6", ["NP_600001"], env={"NCBI_CONFIG__BLAST__DATA_LOADERS": "blastdb"})]
    # windowmasker takes the reader from the configuration
    for x in every_n, ["# comment", "NM_500001", "", "NM_500002.2"], ["NM_999999.1", "NM_500001"], ["500050"], ["not an id!"]:
        r.append(Case("windowmasker", "-mk_counts -infmt seqids -sformat ascii -in @IN@ -out @OUT@/counts", x, env={}))
    r += [Case("windowmasker", "-mk_counts -infmt seqids -sformat obinary -checkdup true -in @IN@ -out @OUT@/counts", every_n, env={}), Case("windowmasker", "-ustat @IN@ -infmt seqids -in @IN@", ["500001"], env={})]
    ids = "NM_500001.2 NM_500002.2"
    r += [Case("windowmasker", "-mk_counts -infmt seqids -sformat ascii -in @IN@ -out @OUT@/counts -exclude_ids @IN@", ["NM_500001.2"], env={})]
    # titles, for which variations are loaded
    for x in ["NM_500060.1"], ["NM_500061.1"], ["NM_500062.1"], ["NM_500063.1"], ["NM_500060", "gi|500061", "NM_500063"]:
        for more in "", "-exclude_ids @IN@.title -text_match true":
            r.append(Case("windowmasker", "-mk_counts -infmt seqids -sformat ascii -in @IN@ -out @OUT@/counts " + more, x, env={"GENBANK_SNP_TABLE": "false"} if len(x) == 3 else {}))
    # the readers that aren't the default
    read = "-mk_counts -infmt seqids -sformat ascii -in @IN@ -out @OUT@/counts"
    for method in "id1", "cache", "cache:id2", "cache;id2", "id2;cache", "id1;id2", "id2;id1", "cache;id1", "ID1", "id1:id2", "none:id1", "none;id2", "none:;id2", "id2;", "cache;id1;id2":
        for x in (["NM_500001"], ["NM_500003.2", "gi|500004", "NM_999999.1"]):
            r.append(Case("windowmasker", read, x, env={"GENBANK_LOADER_METHOD": method}))
    for k, v in (("GENBANK_READER_NAME", "cache;id2"), ("GENBANK_WRITER_NAME", "cache"), ("GENBANK_WRITER_NAME", "other"), ("GENBANK_WRITER_NAME", "other:")):
        for method in "id2", "id1;id2":
            r.append(Case("windowmasker", read, ["NM_500001"], env={k: v, "GENBANK_LOADER_METHOD": method}))
    id1 = {"GENBANK_LOADER_METHOD": "id1"}
    for x in every_n + every_p + bad + ["gnl|ti|500001", "gnl|TRACE_ASSM|7", "gnl|Annot:SNP|500060", "gnl|other|5", "gi|0"]:
        r.append(Case("windowmasker", read, [x], env=id1))
    for x in ["NM_500060.1"], ["gi|500061"], ["NM_500063.1"], ["NM_500060", "gi|500061", "NM_500063"]:
        for more in {}, {"GENBANK_SNP_SPLIT": "false"}, {"GENBANK_SNP_TABLE": "false"}, {"GENBANK_GI_OFFSET": "-3"}:
            r.append(Case("windowmasker", read + " -exclude_ids @IN@.title -text_match true", x, env={**id1, **more}))
    for more in "0", "7", "x", "-500000", "99999999999":
        for method in "id1", "id2":
            r.append(Case("windowmasker", read + " -exclude_ids @IN@.title -text_match true", ["NM_500060.1", "gi|500020", "AB500030.1", "NM_500001"], env={"GENBANK_LOADER_METHOD": method, "GENBANK_GI_OFFSET": more}))
    r += [Case("windowmasker", read, every_n, env=id1), Case("windowmasker", read, every_n, env=id1, http=True)]
    # with a loader for BLAST as well, for which the method is always the same
    r.append(Case("blastn", bn + " -outfmt 7", ["NM_500001"], env={**GB, **id1}))
    I, M = id2.integer, id2.member
    for name, f in {"dropped": ["drop"], "dropped twice": ["drop"] * 2, "always dropped": ["drop"] * 200, "partial": ["partial"], "later": [None, "drop", None, "partial"], "error": [M(1, I(100))], "error 7": [M(1, I(7))] * 9,
                    "third": [None, None, M(1, I(7))], "third 100": [None, None, M(1, I(100))], "third 10": [None, None, M(1, I(10))], "third 1": [None, None, M(1, I(1))], "third 2": [None, None, M(1, I(2))], "second 1": [None, M(1, I(1))],
                    "second 2": [None, M(1, I(2))], "init": [M(0, id2.NULL)], "third init": [None, None, M(0, id2.NULL)] * 9, "second init": [None, M(0, id2.NULL)], "junk": [b"\x6A\x02ab"], "third junk": [None, None, M(10, I(5))]}.items():
        r.append(Case("windowmasker", read, ["NM_500001.2", "NM_500002"], env=id1, fault=nth(*f), name=name))
    for k, v in (("GENBANK_LOADER_METHOD", "id2"), ("GENBANK_LOADER_METHOD_BASE", "id2"), ("GENBANK_LOADER_METHOD", "nothing")):
        r.append(Case("windowmasker", "-mk_counts -infmt seqids -sformat ascii -in @IN@ -out @OUT@/counts", ["NM_500001"], env={k: v}))
    # over HTTP
    r += [Case("blastn", bn + " -outfmt 7", every_n, http=True), Case("blastp", bp + " -outfmt 7", every_p, http=True), Case("blastp", bp + " -outfmt 7", ["NP_600013"], http=True)]
    # trouble
    trouble = {"dropped": ["drop"], "dropped twice": ["drop"] * 2, "always dropped": ["drop"] * 200, "partial": ["partial"], "later": [None, "drop", None, "partial"],
               "server": [("error", 4, "server is tired", 0)], "server always": [("error", 4, "server is tired", 0)] * 200, "connection": [("error", 3, "timed out", 0)], "command": [("error", 2, "no", 0)],
               "unsupported": [("error", 7, "cannot do that", 0)], "invalid": [("error", 8, "strange", 0)], "warning": [("error", 1, "careful", 0)], "obsolete": [("error", 1, "obsolete", 0)]}
    for name, f in trouble.items():
        for ids in (["NP_600001"], ["gi|600020", "NP_600002"]):
            r.append(Case("blastp", bp + " -outfmt 7", ids, fault=nth(*f), name=name))
    r.append(Case("blastp", bp + " -outfmt 7", ["NP_600001"], fault=lambda n, text: "drop", name="no init"))
    for k, v in (("GENBANK_ID2_MAX_CHUNKS_REQUEST_SIZE", "1"), ("GENBANK_ID2_MAX_IDS_REQUEST_SIZE", "1"), ("GENBANK_VDB_WGS", "false"), ("GENBANK_SNP_SCALE_LIMIT", "contig"), ("NCBI_LOG_SESSION_ID", "session1"),
                 ("NCBI_LOG_CLIENT_IP", "127.0.0.9"), ("NCBI_LOG_HIT_ID", "HIT1"), ("GENBANK_ADD_WGS_MASTER", "false")):
        r.append(Case("blastn", bn + " -outfmt 7", ["ABCD01000005.1", "gi|500020"], env={**GB, k: v}))
    return r


def run(where, c, side, port):
    out = f"{where}/{side}"
    os.makedirs(out)
    with open(where + "/in", "w") as f:
        f.write("".join(x + "\n" for x in c.ids or []))
    with open(where + "/in.title", "w") as f:
        f.write("geneV0\nHomo sapiens geneV1\ngeneV3\n")
    server = f"HTTP 127.0.0.1:{port} /id2.fcgi" if c.http else f"STANDALONE 127.0.0.1:{port}"
    env = {**ENV, "ID2_CONN_LOCAL_SERVER_1": server, "ID1_CONN_LOCAL_SERVER_1": server, **c.env}
    args = [a.replace("@OUT@", out).replace("@IN@", where + "/in") for a in c.args]
    r = subprocess.run(["/usr/bin/sandbox-exec", "-p", SANDBOX, (OURS if side == "rust" else NCBI if os.path.exists(f"{NCBI}/{c.program}") else RELEASE) + "/" + c.program] + args,
                       stdin=subprocess.DEVNULL, capture_output=True, env=env, cwd=WORK, timeout=30)
    for name, data in ("stdout", r.stdout), ("stderr", r.stderr), ("status", str(r.returncode).encode()):
        with open(f"{out}/{name}", "wb") as f:
            f.write(data)


def normal(name, data, side, port):
    data = data.replace(RELEASE.encode() + b"/", b"") if RELEASE else data
    data = data.replace(NCBI.encode() + b"/", b"").replace(b"/%s/" % side.encode(), b"/SIDE/").replace(b":%d" % port, b":PORT")
    data = re.sub(rb'"[^"\n]*", line \d+: ', b"", data)
    data = re.sub(rb"(Exception::\w+\)) \S*(?:::\S*)?\(\) - ", rb"\1 - ", data)
    data = re.sub(rb"0x[0-9a-f]{6,}", b"0x", data)
    data = re.sub(rb"current time: [^\n]*", b"current time", data)
    data = re.sub(rb"[0-9A-F]{32}\.\d+", b"HIT", data)
    data = re.sub(rb"(Program:|Execution |Date|create-date)[^\n]*", rb"\1", data) if name == "x" else data
    return data


def one(i, c):
    where = f"{WORK}/id2case{i}"
    subprocess.run(["rm", "-rf", where])
    os.makedirs(where)
    bad, logs, ports = [], {}, {}
    try:
        for side in "ncbi", "rust":
            server = id2.Server(list(BLOBS.values()), c.fault)
            try:
                run(where, c, side, server.port)
            finally:
                server.close()
            ports[side] = server.port
            logs[side] = f"{server.connections} connections\n" + "\n".join(server.log) + "\n"
            with open(f"{where}/{side}/requests", "w") as f:
                f.write(logs[side])
    except Exception as e:
        return f"id2case{i} {c}: {type(e).__name__} ({side}): {str(e)[:200]}"
    for name in sorted(set(os.listdir(where + "/ncbi")) | set(os.listdir(where + "/rust"))):
        x = []
        for side in "ncbi", "rust":
            p = f"{where}/{side}/{name}"
            x.append(normal(name, open(p, "rb").read(), side, ports[side]) if os.path.exists(p) else None)
        if x[0] != x[1]:
            bad.append(name)
    return f"id2case{i} {c}: DIFFERENT {' '.join(bad)}" if bad else None


if __name__ == "__main__":
    BLOBS = id2.blobs(WORK)
    archives()
    todo = [(i, c) for i, c in enumerate(make_cases()) if FILTER in f"id2case{i} {c}"]
    with ThreadPoolExecutor(int(os.environ.get("J", "14"))) as pool:
        bad = [r for r in pool.map(lambda ic: one(*ic), todo) if r]
    print(*bad, sep="\n")
    codes, reached = collections.Counter(), 0
    for i, _ in todo:
        d = f"{WORK}/id2case{i}/ncbi/"
        codes[open(d + "status").read() if os.path.exists(d + "status") else "none"] += 1
        reached += os.path.exists(d + "requests") and open(d + "requests").read().count("\n") > 1
    print(f"{len(bad)} of {len(todo)} cases are different; NCBI's exit codes {dict(codes)}; {reached} cases with requests")
