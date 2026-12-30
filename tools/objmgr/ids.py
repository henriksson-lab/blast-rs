"""Compares which sequence is found for ids that match without being equal: ids.py NCBI-PROGRAM RUST-PROGRAM WORKDIR RUNS SEED

Where the C++ library's `multimap::find` isn't the first of several equal ones, the original has to be linked with a seq_id_tree.cpp that uses
`lower_bound` for `m_ByAcc`, `m_ByName` and `str_map`, or it misses some matches."""
import os, random, re, subprocess, sys

ncbi, rust, W = map(os.path.abspath, sys.argv[1:4])
RUNS, SEED = map(int, sys.argv[4:6])
os.makedirs(W, exist_ok=True)
date = "std { year %d }".__mod__
obj = ["id 5", 'str "5"', 'str "05"', "id -5", 'str "-5"', "id 0", 'str "0"', 'str "-0"', 'str "5a"', 'str "5A"', 'str "+5"', 'str "123456"', "id 123456", 'str "99999999999"']
POOL = [f"local {x}" for x in obj] + [f'general {{ db "{db}", tag {x} }}' for x in obj for db in ("Ab", "aB")]
for mol in "1ABC", "1abc":
    for chain in "", ", chain 65", ', chain-id "A"', ', chain-id "a"', ', chain-id "AA"':
        POOL += [f'pdb {{ mol "{mol}"{rel}{chain} }}' if "chain-id" in chain else f'pdb {{ mol "{mol}"{chain}{rel} }}' for rel in ("", f", rel {date(1999)}", f", rel {date(2001)}", ', rel str "x"')]
for t in "genbank", "embl", "other", "swissprot":
    for acc in ('accession "P12345"', 'accession "p12345"', 'name "AB"', 'name "AB", accession "P12345"', 'name "ab", accession "Q12345"'):
        POOL += [f"{t} {{ {acc}{v} }}" for v in ("", ", version 1", ", version 2")] + [f'{t} {{ {acc}, release "reviewed" }}']


def bioseq(ids, n):
    return f"{{ id {{ {', '.join(ids)} }}, inst {{ repr raw, mol aa, length {n}, seq-data ncbieaa \"{'A' * n}\" }} }}"


bad = lines = failed = 0
for run in range(SEED, SEED + RUNS):
    r = random.Random(run)
    kinds = [x for x in POOL if x.split()[0] in r.sample(["local", "general", "pdb", "genbank", "embl", "other", "swissprot"], 3)]
    # PDB ids that differ in a normal date or in case have the same handle, and the first one that is looked up decides for all in the original
    style = r.choice([lambda x: "std" in x, lambda x: "std" not in x]), r.choice(["1ABC", "1abc"])
    kinds = [x for x in kinds if not x.startswith("pdb") or style[0](x) and style[1] in x]
    n, files = 1, []
    for e in range(r.randint(1, 3)):
        seqs = []
        for ids in range(r.randint(1, 5)):
            seqs.append("seq " + bioseq(r.sample(kinds, r.choice([1, 1, 2])), n))
            n += 1
        files.append(f"{W}/{run}.{e}.asn")
        open(files[-1], "w").write("Seq-entry ::= set { seq-set { " + ", ".join(seqs) + " } }\n")
    open(f"{W}/{run}.q", "w").write("Bioseq ::= " + bioseq(kinds, 1) + "\n")
    out = [subprocess.run([p, f"{W}/{run}.q", *files], capture_output=True, stdin=subprocess.DEVNULL) for p in (ncbi, rust)]
    if out[0].returncode or out[1].returncode:
        # two sequences of an entry with the same id
        failed += 1
        if any(b"CSerialException" in x.stderr for x in out):
            sys.exit(f"unreadable: {files}")
        if bool(out[0].returncode) != bool(out[1].returncode):
            bad += 1
            print("run", run, "status", [x.returncode for x in out], [x.stderr[-200:] for x in out])
        continue
    for q, a, b in zip(kinds, *(x.stdout.decode().splitlines() for x in out)):
        lines += 1
        if len(files) > 1:
            # which one is first in an entry depends on the ids of the others
            a, b = (re.sub(r" entry \w+", "", x) for x in (a, b))
        if a == b:
            continue
        bad += 1
        if bad < 12:
            print("run", run, q, a, b, sep="\n   ")
print(bad, "of", lines, "different;", failed, "of", RUNS, "runs without an answer")
