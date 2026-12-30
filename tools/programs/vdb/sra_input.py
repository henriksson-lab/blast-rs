"""Compares magicblast and igblastn with those of NCBI for queries that are the reads of SRA runs. No machine is contacted: the
programs run in a sandbox without network.

usage: sra_input.py <NCBI's magicblast> <directory of IgBLAST> <our program> <NCBI's blast_vdb_cmd> <work directory> [filter]
The directory of IgBLAST has bin/ and internal_data/. The work directory has the runs in runs/. Differences are kept in diff_input/.
"""
import collections, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

MAGIC, IG, OURS, VDBCMD, WORK = map(os.path.abspath, sys.argv[1:6])
FILTER = sys.argv[6] if len(sys.argv) > 6 else ""
RUNS, DATA, DIFF = WORK + "/runs", WORK + "/input", WORK + "/diff_input"
ENV = {"PATH": "/usr/bin:/bin", "HOME": WORK, "NCBI_DONT_USE_NCBIRC": "1", "BLAST_USAGE_REPORT": "false", "IGDATA": IG}
SMALL = ["ERR1500074", "SRR045450", "SRR053325", "SRR599578", "SRR600096", "SRR1190112", "SRR1190172", "SRR17700086", "SRR9500116", "SRR12200051"]
OTHERS = ["ERR2300649", "SRR1190005", "SRR15550854", "SRR1220000", "DRR016083", "SRR16002598", "SRR17700023", "SRR39001121", "SRR9500136", "ERR1500113"]


def run(cmd):
    t = time.time()
    try:
        p = subprocess.run(["/usr/bin/sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"] + cmd, stdin=subprocess.DEVNULL, capture_output=True, env=ENV, cwd=RUNS, timeout=120)
        return p.returncode, p.stdout, p.stderr, time.time() - t
    except subprocess.TimeoutExpired:
        return "timeout", b"", b"", time.time() - t


def prepare(db):
    """a database of parts of some reads, with changes, so that the reads have hits"""
    path = f"{DATA}/{db}"
    if os.path.exists(path + ".nsq"):
        return
    out = run([VDBCMD, "-db", db, "-entry", "all", "-line_length", "1000000"])[1].decode().split("\n")
    seqs = [s for s in out if s and s[0] != ">"][:4000:7]
    if not seqs:
        # all reads are aligned: the sequences that they are aligned with
        out = run([VDBCMD, "-db", db, "-entry", "all", "-ref", "-line_length", "1000000"])[1].decode().split("\n")
        seqs = [s for s in out if s and s[0] != ">"][:50]
    with open(path + ".fa", "w") as f:
        for i, s in enumerate(seqs):
            f.write(f">s{i}\n{s[:len(s) // 2]}{'' if i % 3 else 'ACGTTGCA'}{s[len(s) // 2:]}\n")
    r = run([f"{IG}/bin/makeblastdb", "-in", path + ".fa", "-dbtype", "nucl", "-out", path, "-parse_seqids"])
    assert r[0] == 0, r


def cases():
    for db in SMALL + OTHERS:
        yield f"magicblast {db}", db, ["magicblast", "-sra", db, "-db", f"{DATA}/{db}"]
        yield f"magicblast {db} tab", db, ["magicblast", "-sra", db, "-db", f"{DATA}/{db}", "-outfmt", "tabular", "-paired"]
    with open(DATA + "/batch", "w") as f:
        f.write("SRR1190112\nSRR1190172\n")
    db = "SRR1190112"
    for name, x in {
        "paired": ["-paired"], "cache": ["-sra_cache"], "fr": ["-paired", "-fr"], "rf": ["-paired", "-rf"], "unaligned": ["-no_unaligned"], "fasta": ["-out_unaligned", "-", "-unaligned_fmt", "fasta"],
        "tab": ["-out_unaligned", "-", "-unaligned_fmt", "tabular"], "score": ["-score", "50"], "trim": ["-no_query_id_trim"], "md": ["-md_tag"], "asn": ["-outfmt", "asn"], "threads": ["-num_threads", "1"],
        "nodiscordant": ["-paired", "-no_discordant"], "limit": ["-limit_lookup", "F"], "user": ["-tag", "x"],
    }.items():
        yield f"magicblast option {name}", db, ["magicblast", "-sra", db, "-db", f"{DATA}/{db}", *x]
    for name, x in {
        "several": ["-sra", "SRR1190112,SRR1190172"], "spaces": ["-sra", "SRR1190112, SRR1190172"], "batch": ["-sra_batch", f"{DATA}/batch"], "missing": ["-sra", "SRR0000001"], "second missing": ["-sra", "SRR1190112,SRR0000001"],
        "both": ["-sra", "SRR1190112", "-sra_batch", f"{DATA}/batch"], "query": ["-sra", "SRR1190112", "-query", f"{DATA}/SRR1190112.fa"], "not a run": ["-sra", "blob_val_inv_chsum.sra"], "path": ["-sra", f"{RUNS}/SRR1190112"],
        "infmt": ["-sra", "SRR1190112", "-infmt", "fastq"], "empty": ["-sra", ""], "no batch": ["-sra_batch", f"{DATA}/nothing"],
    }.items():
        yield f"magicblast runs {name}", db, ["magicblast", *x, "-db", f"{DATA}/{db}"]
    ig = ["igblastn", "-germline_db_V", f"{IG}/internal_data/human/human_V", "-germline_db_D", f"{IG}/internal_data/human/human_V", "-germline_db_J", f"{IG}/internal_data/human/human_V", "-organism", "human", "-evalue", "50"]
    for db in ["SRR053325", "SRR1190112", "SRR599578", "SRR17700086", "SRR9500116", "ERR1500074"]:
        for fmt in ["7", "19", "3"]:
            yield f"igblastn {db} {fmt}", None, [*ig, "-sra", db, "-outfmt", fmt]
    for name, x in {"several": "SRR1190112,SRR1190172", "spaces": " SRR1190112, SRR1190172", "missing": "SRR0000001", "second missing": "SRR1190112,SRR0000001", "empty": "", "commas": ",,"}.items():
        yield f"igblastn runs {name}", None, [*ig, "-sra", x, "-outfmt", "7"]


def normal(r):
    code, out, err, t = r
    lines = out.split(b"\n")
    # the command line
    lines = [re.sub(rb"(\tCL:)\S*", rb"\1", x) if x.startswith(b"@PG") else re.sub(rb"^# \S*magicblast ", b"# ", x) for x in lines]
    # the last digit of numbers is different in NCBI's release builds
    lines = [re.sub(rb"value real \{ (\d{12})\d*, 10, -\d+ \}", rb"value real { \1 }", x) for x in lines]
    err = re.sub(rb"VDB 3\.\d\.\d: \S* ", b"", re.sub(rb'"[^"\n]*", line \d+: ', b"", err)).replace(b" [-no_taxid_expansion]", b"").replace(b"[magicblast] ", b"")
    err = re.sub(rb"WORKER: T\d+", b"WORKER: T", err)
    out_place = rb'(?:"[^"\n]*", line \d+: )?(Error: \(\w+::\w+\)) (?:\S*\(\) )?- '
    err = re.sub(rb"(Exception::\w+\)) \S*(?:::\S*)?\(\) - ", rb"\1 - ", err)
    return code, re.sub(out_place, rb"\1 - ", b"\n".join(lines)), err, t


def compare(case):
    name, _, args = case
    ncbi = MAGIC if args[0] == "magicblast" else f"{IG}/bin/{args[0]}"
    n, o = (normal(run(cmd)) for cmd in ([ncbi] + args[1:], [OURS] + args))
    what = [w for w, a, b in zip(("exit code", "output", "messages"), n, o) if a != b]
    if what:
        base = f"{DIFF}/{re.sub(r'[^A-Za-z0-9.]+', '_', name)}"
        for w, r in (("n", n), ("o", o)):
            with open(f"{base}.{w}", "wb") as f:
                f.write(f"exit code {r[0]}\n== messages\n".encode() + r[2] + b"== output\n" + r[1])
        with open(base + ".args", "w") as f:
            f.write(" ".join(repr(a) for a in args))
    return name, what, n, o


os.makedirs(DATA, exist_ok=True)
os.makedirs(DIFF, exist_ok=True)
for f in os.listdir(DIFF):
    os.unlink(f"{DIFF}/{f}")
todo = [c for c in cases() if re.search(FILTER, c[0])]
count, times, slow = collections.Counter(), [0, 0], []
with ThreadPoolExecutor(int(os.environ.get("J", "6"))) as pool:
    list(pool.map(prepare, sorted({c[1] for c in todo if c[1]})))
    for name, what, n, o in pool.map(compare, todo):
        if what:
            print(f"DIFFERENT {name}: {', '.join(what)}")
        count["different" if what else "the same"] += 1
        count["with output"] += len(n[1]) > 0
        count["exit code 0"] += n[0] == 0
        times[0] += n[3]
        times[1] += o[3]
        slow.append((max(n[3], o[3]), f"{name}: {n[3]:.1f} s, ours {o[3]:.1f} s"))
print(dict(count), f"NCBI {times[0]:.0f} s, ours {times[1]:.0f} s")
print("\n".join(["slowest:"] + [x for _, x in sorted(slow)[:-6:-1]]))
