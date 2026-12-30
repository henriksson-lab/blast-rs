"""Compares the programs for SRA runs and WGS projects with those of NCBI: output, messages and exit code, each on its own. No other
machine is contacted: the programs run in a sandbox that only allows connections to this one, where the stand-in ../remote/id2.py gives
the sequences that they take from GenBank.

usage: cmp.py <directory with NCBI's programs> <our program> <work directory> [filter]
The variable DATATOOL is a directory with NCBI's program datatool. The work directory has the runs in the directory runs/, and the WGS projects that
wgs.py makes in wgs/; the queries are made from their sequences. The names of cases with projects begin with "wgs". Differences are kept in diff/.
"""
import collections, os, random, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)) + x for x in ("", "/../remote")]
import asn, id2, wgs_cases

NCBI, OURS, WORK = map(os.path.abspath, sys.argv[1:4])
FILTER = sys.argv[4] if len(sys.argv) > 4 else ""
SANDBOX = "(version 1)(allow default)(deny network-outbound)(allow network-outbound (remote ip \"localhost:*\"))"
asn.NCBI = os.environ["DATATOOL"]
RUNS, WGS, Q, DIFF = WORK + "/runs", WORK + "/wgs", WORK + "/queries", WORK + "/diff"
ENV = {"PATH": "/usr/bin:/bin", "HOME": WORK, "NCBI_DONT_USE_NCBIRC": "1", "BLAST_USAGE_REPORT": "false", "CONN_LBSMD_DISABLE": "1", "CONN_DISPD_DISABLE": "1", "CONN_LOCAL_ENABLE": "1"}
CODONS = {a + b + c: "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"["ACGT".index(a) * 16 + "ACGT".index(b) * 4 + "ACGT".index(c)] for a in "ACGT" for b in "ACGT" for c in "ACGT"}

ALIGNED = ["ERR2300649", "SRR1190005", "SRR1220000", "SRR1220006", "SRR15550854"]
OTHERS = ["SRR045450", "SRR053325", "SRR599578", "SRR600096", "DRR016083", "ERR1500074", "ERR1500113", "SRR1190112", "SRR1190172", "SRR1300019", "SRR1555042",
          "SRR10000063", "SRR12200051", "SRR16002598", "SRR17700023", "SRR17700086", "SRR39001121", "SRR9500116", "SRR9500136"]
TAB = ["-outfmt", "6"]


def run(which, args, cwd=RUNS, env={}):
    """the exit code, output, messages and time of a program"""
    cmd = [f"{NCBI}/{args[0]}"] + args[1:] if which == "n" else [OURS] + args
    t = time.time()
    try:
        p = subprocess.run(["/usr/bin/sandbox-exec", "-p", SANDBOX] + cmd, stdin=subprocess.DEVNULL, capture_output=True, env={**ENV, **env}, cwd=cwd, timeout=120)
        return p.returncode, p.stdout, p.stderr, time.time() - t
    except subprocess.TimeoutExpired:
        return "timeout", b"", b"", time.time() - t


def make_blastdbs():
    """nt and nr, which the programs look for first: without them they ask NCBI's server, and blast_formatter_vdb gives up"""
    os.makedirs(f"{WORK}/blastdb", exist_ok=True)
    rnd = random.Random(1)
    for name, kind, letters in (("nt", "nucl", "ACGT"), ("nr", "prot", "ARNDCQEGHILKMFPSTWYV")):
        path = f"{WORK}/blastdb/{name}"
        with open(path + ".fa", "w") as f:
            f.write("".join(f">lcl|{name}{i} nothing\n{''.join(rnd.choices(letters, k=300))}\n" for i in range(3)))
        subprocess.run([f"{NCBI}/makeblastdb", "-in", path + ".fa", "-dbtype", kind, "-out", path, "-parse_seqids"], check=True, stdout=subprocess.DEVNULL, env=ENV)
    ENV["BLASTDB"] = f"{WORK}/blastdb"


def fasta(db, *args, cwd=RUNS):
    """[id, sequence] of all"""
    seqs = []
    for line in run("n", ["blast_vdb_cmd", "-db", db, "-entry", "all", *args], cwd)[1].decode().split("\n"):
        if line.startswith(">"):
            seqs.append([line[1:].split()[0].rstrip("|"), ""])
        elif seqs:
            seqs[-1][1] += line
    return seqs


def sequences(db, *args):
    return [s for _, s in fasta(db, *args)]


def genbank():
    """entries for the reference sequences that have accessions"""
    blobs, i = [], 0
    for db in ALIGNED:
        for id, s in fasta(db, "-ref"):
            if id.split("|")[0] not in ("gb", "ref"):
                continue
            i += 1
            taxid = [9606, 10090, 562][i % 3]
            descr = [f'title "reference sequence {i}, complete"', id2.source(["Homo sapiens", "Mus musculus", "Escherichia coli"][i % 3], taxid)]
            ids = [id, f"gi|{8000000 + i}"]
            blobs.append(id2.Blob([ids], [(len(s), 1, taxid)], f"Seq-entry ::= seq {id2.bioseq(ids, id2.raw(s, 'dna'), descr)}"))
    # what a project doesn't have itself
    for ids, info, inst, descr in ((["gb|GABC00000000.1"], (0, 1, 562), "{ repr virtual, mol rna }", ['title "a master"', 'comment "of the project"', id2.source("Escherichia coli", 562)]),
                                   (["gb|EAB00002.1", "gnl|WGS:AAAA02|AAAA02_1_2"], (60, 3, 10090), id2.raw("M" * 60, "aa"), ['title "from GenBank"'])):
        blobs.append(id2.Blob([ids], [info], f"Seq-entry ::= seq {id2.bioseq(ids, inst, descr)}"))
    list(pool.map(id2.Blob.make, blobs))
    return blobs


def changed(rnd, s, letters, rate):
    r = []
    for c in s:
        x = rnd.random()
        if x < rate:
            r.append(rnd.choice(letters))
        elif x < rate * 1.1:
            r.append(c + rnd.choice(letters))
        elif x > rate * 0.1 + rate or x < rate:
            r.append(c)
    return "".join(r)


def protein(s):
    """the longest piece without a stop codon"""
    s = re.sub("[^ACGT]", "A", s)
    frames = ["".join(CODONS[t[i:i + 3]] for i in range(f, len(t) - 2, 3)) for t in (s, s[::-1].translate(str.maketrans("ACGT", "TGCA"))) for f in range(3)]
    return max((p for f in frames for p in f.split("*")), key=len)


def write(name, seqs):
    with open(f"{Q}/{name}", "w") as f:
        for i, s in enumerate(seqs):
            f.write(f">q{i + 1} from {name}\n" + "\n".join(s[j:j + 70] for j in range(0, len(s), 70)) + "\n")


def make_queries(db):
    ref = db in ALIGNED
    name = f"{db}.n"
    if os.path.exists(f"{Q}/{name}") and os.path.exists(f"{Q}/{db}.p"):
        return
    rnd = random.Random(db)
    reads = [s for s in sequences(db) if len(s) > 30]
    nt = [changed(rnd, s[:3000], "ACGT", rate) for s, rate in zip(rnd.sample(reads, min(6, len(reads))), [0, 0.02, 0.05, 0.1, 0.15, 0.2])]
    aa = [changed(rnd, protein(s[:3000]), "ARNDCQEGHILKMFPSTWYV", 0.1) for s in rnd.sample(reads, min(5, len(reads)))]
    if ref:
        for s in sequences(db, "-ref")[:3]:
            for length, rate in ((300, 0.02), (1500, 0.1)):
                at = rnd.randrange(max(1, len(s) - length))
                nt.append(changed(rnd, s[at:at + length], "ACGT", rate))
                aa.append(changed(rnd, protein(s[at:at + length]), "ARNDCQEGHILKMFPSTWYV", 0.1))
    write(f"{db}.p", [s for s in aa if len(s) > 10] or ["MKVLAAGIVGLLLAQWERTY"])
    write(name, nt)


def make_cases():
    for db in ALIGNED + OTHERS:
        mode = ["-sra_mode", "2"] if db in ALIGNED else []
        for prog, q in (("blastn_vdb", f"{Q}/{db}.n"), ("tblastn_vdb", f"{Q}/{db}.p")):
            yield f"{prog} {db}", [prog, "-db", db, "-query", q, *mode]
            yield f"{prog} {db} tab", [prog, "-db", db, "-query", q, *mode, *TAB]
        yield f"blastn_vdb {db} blastn", ["blastn_vdb", "-db", db, "-query", f"{Q}/{db}.n", "-task", "blastn", *mode, *TAB]
    # formats and options
    for db in ["ERR2300649", "SRR1190005", "SRR1190112", "SRR16002598", "SRR053325"]:
        for prog, q in (("blastn_vdb", f"{Q}/{db}.n"), ("tblastn_vdb", f"{Q}/{db}.p")):
            base = [prog, "-db", db, "-query", q, "-sra_mode", "2" if db in ALIGNED else "0"]
            for fmt in [str(i) for i in range(19)] + ["6 qseqid sseqid sallseqid sacc sgi stitle salltitles staxids sscinames slen sstrand qcovs sseq", "7 std staxid stitle", "17 SQ SR"]:
                yield f"{prog} {db} outfmt {fmt}", base + ["-outfmt", fmt]
            for name, opts in {
                "threads": ["-num_threads", "4"], "html": ["-html"], "few": ["-num_descriptions", "3", "-num_alignments", "2"], "line": ["-line_length", "100"], "deflines": ["-parse_deflines"],
                "gis": ["-show_gis"], "range": ["-query_loc", "10-90"], "evalue": ["-evalue", "1e-20"], "max": ["-max_target_seqs", "3", *TAB], "ungapped": ["-ungapped", *(["-comp_based_stats", "F"] if prog[0] == "t" else [])],
                "filtered": ["-include_filtered_reads", *TAB], "hsps": ["-max_hsps", "1", *TAB], "word": ["-word_size", "20" if prog[0] == "b" else "5", *TAB], "lcase": ["-lcase_masking"],
                "dbsize": ["-dbsize", "10000000", *TAB], "culling": ["-culling_limit", "2", *TAB],
            }.items():
                yield f"{prog} {db} {name}", base + opts
            for mode in "012":
                yield f"{prog} {db} mode{mode}", [prog, "-db", db, "-query", q, "-sra_mode", mode]
    # several runs
    many = "SRR1190112 SRR1190172 SRR053325 ERR2300649"
    for prog, x in (("blastn_vdb", "n"), ("tblastn_vdb", "p")):
        for n in ("1", "2", "4"):
            for mode in "012":
                yield f"{prog} many {n} {mode}", [prog, "-db", many, "-query", f"{Q}/ERR2300649.{x}", "-num_threads", n, "-sra_mode", mode]
        yield f"{prog} path", [prog, "-db", f"{RUNS}/SRR1190112", "-query", f"{Q}/SRR1190112.{x}"]
        yield f"{prog} path tab", [prog, "-db", f"./SRR1190112", "-query", f"{Q}/SRR1190112.{x}", *TAB]
        # what goes wrong
        for name, args in {
            "help": ["-help"], "h": ["-h"], "version": ["-version"], "none": [], "nodb": ["-query", f"{Q}/SRR1190112.{x}"], "noquery": ["-db", "SRR1190112"],
            "missing": ["-db", "SRR0000001", "-query", f"{Q}/SRR1190112.{x}"], "broken": ["-db", "blob_val_inv_chsum.sra", "-query", f"{Q}/SRR1190112.{x}"], "file": ["-db", f"{Q}/SRR1190112.n", "-query", f"{Q}/SRR1190112.{x}"],
            "option": ["-db", "SRR1190112", "-query", f"{Q}/SRR1190112.{x}", "-word_size", "1"], "mode": ["-db", "SRR1190112", "-query", f"{Q}/SRR1190112.{x}", "-sra_mode", "3"], "unknown": ["-dbx", "a"],
            "noref": ["-db", "SRR1190112", "-query", f"{Q}/SRR1190112.{x}", "-sra_mode", "1"], "empty": ["-db", "SRR1190112", "-query", "/dev/null"],
        }.items():
            yield f"{prog} error {name}", [prog, *args]
    for db in ["ERR15001245", "ERR15001247", "ERR15001256", "ERR15001281", "SRR6050012", "SRR6050162"]:
        yield f"outside references {db}", ["blastn_vdb", "-db", db, "-query", f"{Q}/ERR2300649.n", "-sra_mode", "2"]
    # archives of NCBI's programs
    for db in ["ERR2300649", "SRR1190112"]:
        for prog, x in (("blastn_vdb", "n"), ("tblastn_vdb", "p")):
            for fmt in [str(i) for i in range(19)] + ["6 std stitle staxid"]:
                yield f"blast_formatter_vdb {prog} {db} outfmt {fmt}", ["blast_formatter_vdb", "-archive", f"{Q}/{prog}.{db}.asn", "-outfmt", fmt]
            yield f"blast_formatter_vdb {prog} {db} html", ["blast_formatter_vdb", "-archive", f"{Q}/{prog}.{db}.asn", "-html", "-num_alignments", "5"]
    for name, args in {"help": ["-help"], "version": ["-version"], "none": [], "query": ["-archive", f"{Q}/SRR1190112.n"], "missing": ["-archive", "nothing"]}.items():
        yield f"blast_formatter_vdb error {name}", ["blast_formatter_vdb", *args]
    # sequences and information
    for db in ALIGNED + OTHERS:
        ids = [f"gnl|SRA|{db}.{i}.{j}" for i in (1, 2, 7) for j in (1, 2)]
        yield f"blast_vdb_cmd {db} info", ["blast_vdb_cmd", "-db", db, "-info"]
        yield f"blast_vdb_cmd {db} entries", ["blast_vdb_cmd", "-db", db, "-entry", ",".join(ids)]
        yield f"blast_vdb_cmd {db} entries short", ["blast_vdb_cmd", "-db", db, "-entry", ",".join(x[8:] for x in ids), "-line_length", "50"]
        yield f"blast_vdb_cmd {db} batch", ["blast_vdb_cmd", "-db", db, "-entry_batch", f"{Q}/{db}.ids", "-outfmt", "%a %l %t"]
        yield f"blast_vdb_cmd {db} paths", ["blast_vdb_cmd", "-db", db, "-paths"]
        yield f"blast_vdb_cmd {db} pathsall", ["blast_vdb_cmd", "-db", db, "-paths_all"]
        with open(f"{Q}/{db}.ids", "w") as f:
            f.write("\n".join(ids + ["gnl|SRA|nothing.1.1"]) + "\n")
    for name, args in {
        "help": ["-help"], "h": ["-h"], "version": ["-version"], "none": [], "many": ["-db", many, "-info"], "manypaths": ["-db", many, "-paths"], "missing": ["-db", "SRR0000001", "-info"],
        "dbsfile": ["-dbs_file", f"{Q}/dbs", "-info"], "dbsfilepaths": ["-dbs_file", f"{Q}/dbs", "-paths"], "format": ["-db", "SRR1190112", "-entry", "all", "-outfmt", "abc"], "entry": ["-db", "SRR1190112", "-entry", "gnl|SRA|SRR1190112.999999.1"],
        "noentry": ["-db", "SRR1190112"], "ref": ["-db", "SRR15550854", "-entry", "MN908947.3", "-ref"], "manyentries": ["-db", many, "-entry", "gnl|SRA|SRR1190172.1.1,gnl|SRA|SRR1190112.1.1"],
    }.items():
        yield f"blast_vdb_cmd other {name}", ["blast_vdb_cmd", *args]


def make_wgs_queries(db):
    if not os.path.exists(f"{WGS}/{db}") or os.path.exists(f"{Q}/{db}.p"):
        return
    rnd = random.Random(db)
    seqs = [s for _, s in fasta(db, cwd=WGS) if len(s) > 100]
    pieces = [s[at:at + 400] for s in seqs[:12] for at in (0, rnd.randrange(max(1, len(s) - 400)))]
    pieces = [x for x in pieces if x.count("N") < len(x) // 2]
    write(f"{db}.p", [x for x in (changed(rnd, protein(s), "ARNDCQEGHILKMFPSTWYV", 0.05) for s in pieces) if len(x) > 15][:12])
    write(f"{db}.n", [changed(rnd, s, "ACGT", 0.05 * (i % 4)) for i, s in enumerate(pieces)][:12])


def normal(r):
    code, out, err, t = r
    out = out.replace(NCBI.encode() + b"/", b"")
    # The last digits of e-values are different in NCBI's release builds; programs built from the source give those of ours.
    out = re.sub(rb"\b(\d\.\d{11})\d+(e-\d+)", rb"\1\2", out)
    out = re.sub(rb"\{ (\d{12})\d*, 10, -\d+ \}", rb"{ \1 }", out)
    out = re.sub(rb"(<(?:BlastHsp|Hsp)_evalue>\d\.\d{11})\d+", rb"\1", out)
    out = re.sub(rb'("real": )([-+.e0-9]+)', lambda m: m[1] + b"%.12g" % float(m[2]), out)
    out = re.sub(rb"(Package: blast 2\.17\.0), build .*", rb"\1", out)
    err = re.sub(rb" *Stack trace:\n(?: +\S+ :0 .*\n)+", b"", err)
    # the place in the source
    err = re.sub(rb'"[^"\n]*", line \d+: ', b"", err)
    err = re.sub(rb"(Exception::\w+\))(?: \S*(?:::\S*)?\(\))? - ", rb"\1 ", err)
    return code, out, err, t


def compare(case):
    name, args, *where = case
    n, o = map(normal, (run("n", args, *where), run("o", args, *where)))
    what = [x for x, a, b in zip(("exit code", "output", "messages"), n, o) if a != b]
    if what:
        stem = f"{DIFF}/" + re.sub(r"[^\w.]+", "_", name)
        for which, r in (("n", n), ("o", o)):
            with open(f"{stem}.{which}", "wb") as f:
                f.write(f"exit code {r[0]}\n== messages\n".encode() + r[2] + b"== output\n" + r[1])
        with open(f"{stem}.args", "w") as f:
            f.write(" ".join(f"'{a}'" for a in args) + "\n" + "".join(f"{x}\n" for x in where))
    return name, what, n, o


for d in (Q, DIFF):
    os.makedirs(d, exist_ok=True)
for f in os.listdir(DIFF):
    os.remove(f"{DIFF}/{f}")
with open(f"{Q}/dbs", "w") as f:
    f.write("SRR1190112\nSRR045450\nERR2300649\n")
make_blastdbs()
with ThreadPoolExecutor(int(os.environ.get("J", 10))) as pool:
    server = id2.Server(genbank())
    ENV["ID2_CONN_LOCAL_SERVER_1"] = f"STANDALONE 127.0.0.1:{server.port}"
    list(pool.map(make_queries, ALIGNED + OTHERS))

    def archive(x):
        prog, q, db = x
        if not os.path.exists(f"{Q}/{prog}.{db}.asn"):
            run("n", [prog, "-db", db, "-query", f"{Q}/{db}.{q}", "-outfmt", "11", "-out", f"{Q}/{prog}.{db}.asn", "-sra_mode", "2" if db in ALIGNED else "0"])
    list(pool.map(archive, [(p, q, db) for p, q in (("blastn_vdb", "n"), ("tblastn_vdb", "p")) for db in ("ERR2300649", "SRR1190112")]))
    cases = list(make_cases())
    if os.path.exists(WGS):
        list(pool.map(make_wgs_queries, wgs_cases.PROJECTS))
        cases += [("wgs " + c[0], *c[1:]) for c in wgs_cases.make_cases(WGS, Q, RUNS)]
    cases = [c for c in cases if re.search(FILTER, c[0])]
    same, slow = collections.Counter(), []
    times = [0, 0]
    hits = 0
    for name, what, n, o in pool.map(compare, cases):
        prog = name.split()[0]
        same[prog, not what] += 1
        times[0] += n[3]
        times[1] += o[3]
        hits += len(n[1]) > 0
        if what:
            print(f"DIFFERENT {name}: {', '.join(what)}", flush=True)
        slow.append((max(n[3], o[3]), f"{name}: {n[3]:.1f} s, ours {o[3]:.1f} s"))
for (prog, ok), k in sorted(same.items()):
    print(prog, "the same" if ok else "different", k)
print(f"{len(server.log)} requests to the stand-in for GenBank")
print(f"{len(cases)} cases, {hits} with output, NCBI {times[0]:.0f} s, ours {times[1]:.0f} s")
print("\n".join(["slowest:"] + [x for _, x in sorted(slow)[:-9:-1]]))
