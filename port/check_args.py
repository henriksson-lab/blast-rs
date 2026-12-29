"""Compares help, argument errors and option errors of the translated programs with NCBI's.

usage: check_args.py NCBI_BIN_DIR RUST_DIR SCRATCH_DIR [CASES] [SEED]

RUST_DIR has links named like the programs to target/release/examples/args_check. It stops where the search would
start; NCBI's program then stops at the database, which doesn't exist.
"""
import collections
import concurrent.futures
import os
import random
import re
import subprocess
import sys

NCBI, RUST, SCRATCH = map(os.path.abspath, sys.argv[1:4])
CASES = int(sys.argv[4]) if len(sys.argv) > 4 else 3000
SEED = int(sys.argv[5]) if len(sys.argv) > 5 else 1
PROGRAMS = "blastp blastn blastx tblastn tblastx psiblast deltablast rpsblast rpstblastn".split()
INTS = "0 1 2 3 4 5 6 7 8 11 16 18 20 21 28 50 100 101 500 -1 -3 -100 2147483647 2147483648 99999999999999999999 +5 1.5 x 007".split() + ["", " 7", "7 "]
FLOATS = "0 1 10 0.1 1e-5 1E10 -1 50 100 100.5 0.05 0.25 0.5 .3 5. 1e400 1e-400 nan inf abc 0x10 1,5 1e".split() + ["", " 1", "1 "]
STRINGS = ["", " ", "x", "0", "1", "2", "3", "D", "F", "T", "2u", "2U", "1u", "yes", "no", "12 2.2 2.5", "20 64 1", "20 64", "a b c", "1 2 3 4", "20  64 1", "1.5 64 1", "BLOSUM62", "BLOSUM45",
    "blosum62", "PAM30", "NOSUCH", "plus", "minus", "both", "coding", "optimal", "coding_and_optimal", "megablast", "blastn", "dc-megablast", "blastn-short", "blastp", "blastp-fast", "blastp-short",
    "blastx", "blastx-fast", "tblastn", "tblastn-fast", "rmblastn", "1-10", "10-1", "0-5", "5-5", "5-", "-5", "a-b", "1-2-3", "3 - 9", "true", "false", "T", "nosuchdb", "9606", "9606,10090", "a,b", "100", "human[orgn]"]
FMTS = ["0", "1", "4", "5", "6", "7", "10", "11", "17", "18", "19", "20", "21", "22", "-1", "x", "6 qseqid sseqid", "6 delim=@ qseqid", "6 delim=; staxids", "10 delim=/ frames", "6 delim", "6 delim= qseqid", "6 delim=<> salltitles",
    "17 SQ", "7  qacc", " 6 ", "5 qacc", "delim=@", "6 delim=@ qacc delim=@", "20 qacc delim=;", ""]


def make_files():
    files = {"empty": b"", "gis": b"1\n2\n", "ids": b"P01013\n", "taxids": b"9606\n10090\n", "badtax": b"9606\nabc\n", "seq.fa": b">a\nMKVLAAGIVGLPLALA\n", "nt.fa": b">n\nACGTACGTACGTAGCTAGCTAGCTAGCATCGA\n",
        "two.fa": b">a\nMKVLA\n>b\nWWW\n", "empty.fa": b">a\n>b\nMMM\n", "bad.fa": b"!!??\n", "phi": b"ID  x\nPA  [LIV]-G-x(2)-A\n", "phi2": b"PA\n", "phi3": b"ID  x\n", "phi4": b"PA  \n", "phi5": b"PA  ]]\n",
        "pssm.txt": b"PssmWithParameters ::= {\n x\n}\n", "bin": bytes(range(40)), "x.xml": b"<?xml version='1.0'?>\n<a/>\n"}
    for name, data in files.items():
        with open(os.path.join(SCRATCH, name), "wb") as f:
            f.write(data)
    return list(files) + ["nosuchfile", "/nonexistent/f", "-", "."]


def options(program):
    text = subprocess.run([os.path.join(NCBI, program), "-help"], capture_output=True, text=True).stdout
    found = re.findall(r"^ -(\w+)(?: <([^>]*)>)?$", re.sub(r"\n {2,}(?=[^\n]*>$)", " ", text, flags=re.M), re.M)
    # "remote" would contact NCBI
    return [(n, t) for n, t in found if n not in ("h", "help", "version", "remote")]


def value(rnd, name, type_, files):
    r = rnd.random()
    if name == "outfmt" and r < 0.95:
        return rnd.choice(FMTS)
    if "File" in type_ or name in ("gilist", "seqidlist", "negative_gilist", "negative_seqidlist", "taxidlist", "negative_taxidlist", "ipglist", "negative_ipglist", "window_masker_db", "filtering_db"):
        return "o.out" if name in ("out", "out_pssm", "out_ascii_pssm", "export_search_strategy") else rnd.choice(files)
    if "Permissible" in type_ and r < 0.8:
        allowed = re.findall(r"[`']([^`']+)[`']", type_)
        if allowed:
            return rnd.choice(allowed)
    if "Integer" in type_ or "Int8" in type_:
        m = re.search(r">=(\d+)", type_)
        if m and r < 0.6:
            return str(int(m[1]) + rnd.choice([0, 0, 1, 2, 10, -1]))
        return rnd.choice(INTS)
    if "Real" in type_:
        return rnd.choice(FLOATS)
    return rnd.choice(STRINGS)


def make_case(rnd, opts, files):
    args = []
    for _ in range(rnd.choice([1, 1, 2, 2, 3, 4, 6])):
        name, type_ = rnd.choice(opts)
        if rnd.random() < 0.02:
            name = name[:-1]
        if name == "import_search_strategy":
            continue
        if not type_:
            args.append("-" + name if rnd.random() < 0.97 else f"-{name}=1")
        elif rnd.random() < 0.15:
            args.append(f"-{name}={value(rnd, name, type_, files)}")
        else:
            args += ["-" + name] + ([value(rnd, name, type_, files)] if rnd.random() < 0.98 else [])
    r = rnd.random()
    if r < 0.85:
        args += ["-db", "nosuchdb"]
    elif r < 0.93:
        args += ["-subject", rnd.choice(files)]
    if rnd.random() < 0.05:
        args.insert(rnd.randrange(len(args) + 1), rnd.choice(["--", "-", "extra", "-nosuch", "-logfile", "-dryrun"]))
    return args


def run(side, program, args):
    cwd = os.path.join(SCRATCH, "run", side)
    env = dict(os.environ, NCBI_DONT_USE_NCBIRC="1", BLAST_USAGE_REPORT="false", BLASTDB="", NCBI_CONFIG__BLAST__DATA_LOADERS="none")
    try:
        r = subprocess.run([os.path.join(NCBI if side == "ncbi" else RUST, program)] + args, stdin=subprocess.DEVNULL, capture_output=True, cwd=cwd, env=env, timeout=60)
    except subprocess.TimeoutExpired:
        return "timeout", b"", b""
    return r.returncode, r.stdout, r.stderr


def compare(case):
    program, args = case
    a, b = run("ncbi", program, args), run("rust", program, args)
    if b[2].endswith(b"OPTIONS OK\n"):
        warnings = b[2][: -len(b"OPTIONS OK\n")]
        # the rest comes from the search
        ok = a[2].startswith(warnings) and not re.search(rb"query/options error|Command line argument|^Error: ", a[2][len(warnings):])
        return case, "ok" if ok else "DIFF", "options", a, b
    # these name the source file and function
    strip = lambda t: re.sub(rb'(T\d+ )?"[^"\n]*", line \d+: Error: (\([\w:]+\)) ([\w:~]+\(\) )?- ', rb"\2 ", t)
    return case, "ok" if (a[0], a[1], strip(a[2])) == (b[0], b[1], strip(b[2])) else "DIFF", "error", a, b


def main():
    for side in ("ncbi", "rust"):
        os.makedirs(os.path.join(SCRATCH, "run", side), exist_ok=True)
    files = [f if f[0] in "/-." or f == "nosuchfile" else os.path.join(SCRATCH, f) for f in make_files()]
    rnd = random.Random(SEED)
    opts = {p: options(p) for p in PROGRAMS}
    cases = [(p, [h]) for p in PROGRAMS for h in ("-h", "-help")] + [(p, []) for p in PROGRAMS]
    for _ in range(CASES):
        p = rnd.choice(PROGRAMS)
        cases.append((p, make_case(rnd, opts[p], files)))
    count = collections.Counter()
    shown = 0
    with concurrent.futures.ThreadPoolExecutor(12) as pool:
        for case, result, kind, a, b in pool.map(compare, cases):
            count[result, kind] += 1
            if result == "DIFF" and shown < int(os.environ.get("SHOW", 15)):
                shown += 1
                tail = lambda r: (r[0], r[2].decode(errors="replace")[-600:].split("=" * 72)[-1].strip())
                print("DIFF", case[0], case[1], "\n  ncbi", tail(a), "\n  rust", tail(b))
    print(dict(count))
    return 1 if any(r == "DIFF" for r, _ in count) else 0


sys.exit(main())
