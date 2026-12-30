#!/usr/bin/python3 -I
"""Compares the feature functions, tools/features/dump.cpp with examples/feature_dump.rs, on random entries.

usage: cmp.py <C++ program> <Rust program> <work dir> [runs] [entries per run] [first seed]

With TABLES in the environment this part of the entries has features in tables, too, see tables.py.
"""
import importlib.util, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("titles", here + "/../programs/database/titles.py")
titles = importlib.util.module_from_spec(spec)
spec.loader.exec_module(titles)
spec = importlib.util.spec_from_file_location("tables", here + "/tables.py")
tables = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tables)

N, P, W = sys.argv[1:4]
RUNS, ENTRIES, SEED = (int(x) for x in (sys.argv[4:] + ["40", "12", "1"][len(sys.argv) - 4:]))
TABLES = float(os.environ.get("TABLES", 0))


class Far(titles.Gen):
    """also contigs made of other sequences"""
    known = ()
    segs = ()
    prots = ()

    def nucfeats(self, segs, circ, pids):
        self.segs, self.prots = list(segs), [(x, 30) for x in pids]
        return super().nucfeats(segs, circ, pids)

    def annots(self, feats):
        ret = super().annots(feats)
        if not TABLES or not self.segs or not self.p(TABLES):
            return ret
        segs = self.segs + (list(self.known) if self.p(.2) else [])
        more = ", ".join(tables.Tables(self).annot(segs, self.prots) for _ in range(self.r.choice([1, 1, 2])))
        return ret[:-1] + ", " + more + " }" if ret else ", annot { %s }" % more

    def contig(self, segs):
        r = self.r
        i = self.nucid()[0]
        parts, length = [], 0
        for _ in range(r.randint(1, 4)):
            if self.p(.2):
                n = r.randint(1, 20)
                parts.append("literal { length %d }" % n)
            else:
                s, m = self.pick(segs)
                if self.p(.3):
                    a, b = 0, m - 1
                else:
                    a, b = sorted(r.sample(range(m), 2))
                n = b - a + 1
                parts.append("loc int { from %d, to %d, strand %s, id %s }" % (a, b, self.pick(["plus", "minus"]), s))
            length += n
        if length < 12:
            parts.append("literal { length 12 }")
            length += 12
        circ = self.p(.2)
        d = ["source " + self.source()] if self.p(.5) else []
        if self.p(.15):
            d.append('user { type str "FeatureFetchPolicy", data { { label str "Policy", data str "%s" } } }' % self.pick(["OnlyNearFeatures", "AllowFarFeatures"]))
        mol = self.molinfo(self.pick(["genomic", "mRNA"]))
        return (i, length), "seq { id { %s }, descr { %s }, inst { repr delta, mol dna, length %d%s, ext delta { %s } }%%s }" % (
            i, ", ".join([mol] + d), length, ", topology circular" if circ else "", ", ".join(parts)), circ

    def far(self):
        r = self.r
        pids = [self.protid() for _ in range(r.choice([1, 2, 3]))]
        prots = [self.prot(p) for p in pids]
        segs, seqs = [], []
        for _ in range(r.randint(1, 3)):
            i, kind = self.nucid()
            n = r.randint(30, 120)
            body, circ = self.nuc(i, kind, n)
            segs.append((i, n))
            seqs.append(("seq " + body, segs[-1], circ))
        for _ in range(r.randint(1, 3)):
            # of these, earlier contigs, and sequences of other entries
            seg, body, circ = self.contig(segs + (list(self.known) if self.p(.3) else []))
            segs.append(seg)
            seqs.append((body, seg, circ))
        self.known = list(self.known) + segs
        out = []
        for body, seg, circ in seqs:
            out.append(body % self.annots(self.nucfeats([seg], circ, pids) if self.p(.6) else []))
        shared = self.annots(self.nucfeats(segs, False, pids)) if self.p(.5) else ""
        r.shuffle(out)
        return "set { class genbank, descr { source %s }, seq-set { %s }%s }" % (self.source(), ", ".join(out + prots), shared)


def vary(g, text):
    """techniques, keywords and ids that only matter for titles"""
    r = g.r
    tech = lambda: g.pick(["htgs-0", "htgs-1", "htgs-2", "htgs-3", "est", "sts", "survey", "wgs", "tsa"])
    text = re.sub(r"molinfo { biomol (?!peptide)[\w-]+", lambda m: m[0] + (", tech " + tech() if g.p(.4) else ""), text)

    def more(m):
        d = []
        if g.p(.3):
            words = r.sample(["HTGS_DRAFT", "htgs_cancelled", "HTGS_POOLED_MULTICLONE", "TPA:experimental", "TPA:inferential", "x"], r.randint(1, 3))
            d.append('genbank { keywords { %s } }' % ", ".join('"%s"' % x for x in words))
        if g.p(.05):
            d.append('title "%s"' % g.pick(["TPA: x. ", "tpa_exp: y", "some LOW-PASS title..", "a complete sequence .", " "]))
        if g.p(.1):
            d.append('org { taxname "%s" }' % g.pick(titles.TAX))
        if g.p(.1):
            d.append('pdb { deposition std { year 2001 }, class "x", compound { "a compound" }, source { "y" } }')
        return m[0] + "".join(x + ", " for x in d)
    text = re.sub(r"descr { ", more, text)

    def ids(m):
        k = r.randint(1, 10 ** 6)
        more = g.pick(['general { db "LAB%d", tag str "tag%d" }' % (k, k), 'pdb { mol "%04d", chain %d }' % (k % 10000, g.pick([65, 98, 10])), 'patent { seqid %d, cit { country "US", id number "%d" } }' % (k % 100, k),
                       'genbank { accession "ABCD01%06d", version 1 }' % (0 if g.p(.3) and not g.wgs else k), 'tpe { accession "BK%06d", version 1 }' % k])
        g.wgs = g.wgs or "ABCD01000000" in more
        return m[0] + (more + ", " if g.p(.2) else "")
    return re.sub(r"seq { id { ", ids, text)


def one(seed):
    g = Far(seed)
    g.wgs = False
    d = "%s/f%d" % (W, seed)
    os.makedirs(d, exist_ok=True)
    paths = []
    for i in range(ENTRIES):
        paths.append("%s/%d.asn" % (d, i))
        with open(paths[-1], "w") as f:
            text = g.far() if g.p(.7) else g.entry()
            f.write("Seq-entry ::= %s\n" % (vary(g, text) if g.p(.5) else text))
    out = []
    for name, prog in (("n", N), ("r", P)):
        x = subprocess.run([prog, *paths], capture_output=True, stdin=subprocess.DEVNULL, timeout=100)
        with open("%s/%s.out" % (d, name), "wb") as f:
            f.write(x.stdout)
        out.append((x.returncode, x.stdout.decode().splitlines(), x.stderr.decode()[-300:]))
    a, b = out
    # The original has entries and equal features in the order of their addresses, so it can have several results
    for i in range(int(os.environ.get("AGAIN", 12))):
        if a[:2] == b[:2]:
            break
        x = subprocess.run([N, *paths], capture_output=True, stdin=subprocess.DEVNULL, timeout=100, env={**os.environ, "SHUFFLE": str(i + 1)})
        if x.stdout.decode().splitlines() == b[1]:
            a = b
    bad = []
    if a[0] or b[0]:
        bad.append("seed %d: status %d and %d\n  N %s\n  R %s" % (seed, a[0], b[0], a[2], b[2]))
    seq = ""
    k = 0
    for i, (x, y) in enumerate(zip(a[1], b[1])):
        if x.startswith("=="):
            seq = x
        # a memory error of the original
        if x != y and "CObject is corrupted" not in x:
            k += 1
            if k <= 2:
                bad.append("seed %d line %d %s\n  N %s\n  R %s" % (seed, i + 1, seq, x, y))
    if len(a[1]) != len(b[1]):
        bad.append("seed %d: %d and %d lines" % (seed, len(a[1]), len(b[1])))
    mapped = sum("mode 1" in x for x in a[1])
    return len(a[1]), mapped, bad


os.makedirs(W, exist_ok=True)
with ThreadPoolExecutor(8) as ex:
    res = list(ex.map(one, range(SEED, SEED + RUNS)))
print("%d sequences, %d lines, %d of %d runs differ" % (sum(r[1] for r in res), sum(r[0] for r in res), sum(bool(r[2]) for r in res), RUNS))
for x in [x for r in res for x in r[2]][:int(os.environ.get("LIMIT", "12"))]:
    print(x[:900])
