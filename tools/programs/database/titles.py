#!/usr/bin/python3 -I
"""Titles made from features: random ASN.1 entries without titles, through makeblastdb and blastdbcmd of both versions.

usage: titles.py <NCBI bin dir> <our bin dir> <work dir> [files] [entries per file] [first seed]
"""
import os, random, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

AA = "ACDEFGHIKLMNPQRSTVWY"
TAX = ["Homo sapiens", "Drosophila melanogaster", "synthetic construct", "Cloning vector pX", "Escherichia coli K-12", "Tobacco mosaic virus"]
WORDS = ["kinase", "hypothetical protein", "uncharacterized protein", "hypothetical protein, isoform A", "uncharacterized protein isoform X2",
         "CG1234-PA, isoform B", "ligase [Homo sapiens]", "actin; beta.", "protein CG77-PB", "Hypothetical protein", "transporter ,  type 2", "x [NAD+]"]


class Gen:
    def __init__(self, seed):
        self.r = random.Random(seed)
        self.seed = seed
        self.n = 0

    def p(self, x):
        return self.r.random() < x

    def pick(self, xs):
        return self.r.choice(xs)

    def source(self, tax=None):
        r = self.r
        s = 'org { taxname "%s"' % (tax or self.pick(TAX))
        if self.p(.4):
            mods = [m for m in ('{ subtype strain, subname "S1" }', '{ subtype isolate, subname "iso2" }') if self.p(.5)]
            s += ', orgname { %s }' % ('mod { %s }' % ", ".join(mods) if mods else 'lineage "a; b"')
        s += ' }'
        g = "genome %s, " % self.pick(["mitochondrion", "chloroplast", "plasmid", "genomic", "chromosome", "nucleomorph"]) if self.p(.3) else ""
        sub = ""
        if self.p(.3):
            sub = ', subtype { %s }' % ", ".join('{ subtype %s, name "%s" }' % (t, v) for t, v in r.sample([("chromosome", "7"), ("clone", "c1"), ("clone", "c1; c2"), ("map", "7q31")], r.randint(1, 2)))
        return "{ %s%s%s }" % (g, s, sub)

    def nucid(self):
        self.n += 1
        k = self.seed * 1000 + self.n
        f = self.pick(["genbank", "genbank", "local", "NM", "NR", "XM", "NC", "tpg", "general"])
        if f == "genbank" or f == "tpg":
            return '%s { accession "AB%06d", version 1 }' % (f, k), f
        if f == "local":
            return 'local str "n%d"' % k, f
        if f == "general":
            return 'general { db "LAB", tag str "n%d" }' % k, f
        return 'other { accession "%s_%s", version 1 }' % (f, "%06d" % (k % 1000000) if self.p(.5) else "%09d" % k), f

    def protid(self):
        self.n += 1
        k = self.seed * 1000 + self.n
        return self.pick(['genbank { accession "AAA%05d", version 1 }' % (k % 100000), 'other { accession "NP_%09d", version 1 }' % k, 'local str "p%d"' % k])

    def ival(self, id, a, b, strand, partial=False):
        f = ", fuzz-from lim lt" if partial and self.p(.5) else ""
        t = ", fuzz-to lim gt" if partial and self.p(.5) else ""
        return "{ from %d, to %d, strand %s, id %s%s%s }" % (a, b, strand, id, f, t)

    def loc(self, parts):
        """parts: (id, from, to, strand), in biological order"""
        if len(parts) == 1:
            i, a, b, s = parts[0]
            if a == b:
                return "pnt { point %d, strand %s, id %s }" % (a, s, i)
            return "int " + self.ival(i, a, b, s, self.p(.2))
        if self.p(.4):
            return "packed-int { %s }" % ", ".join(self.ival(*x) for x in parts)
        return "mix { %s }" % ", ".join("int " + self.ival(*x) for x in parts)

    def exons(self, segs, circular):
        """a random spliced location on one of the sequences, or over several"""
        r = self.r
        strand = self.pick(["plus", "plus", "minus", "unknown"])
        i, length = self.pick(segs)
        cuts = sorted(r.sample(range(length), 2 * r.randint(1, 3)))
        parts = [(i, cuts[k], cuts[k + 1], strand) for k in range(0, len(cuts), 2)]
        if circular and self.p(.4):
            a, b = sorted(r.sample(range(1, length - 1), 2))
            parts = [(i, b, length - 1, strand), (i, 0, a, strand)]
        elif len(segs) > 1 and self.p(.4):
            parts = [(x, *sorted(r.sample(range(n), 2)), strand) for x, n in segs]
        if strand == "minus":
            parts.reverse()
        if self.p(.05):
            i, a, b, s = parts[-1]
            parts[-1] = (i, a, b, "minus" if s != "minus" else "plus")
        return parts

    def sub(self, parts):
        """a part of a location, by whole and shortened exons"""
        r = self.r
        k = r.randint(0, len(parts) - 1)
        out = [list(x) for x in parts[k:r.randint(k + 1, len(parts))]]
        if self.p(.5):
            out[0][1] = r.randint(out[0][1], out[0][2])
        if self.p(.2):
            out[-1][2] = r.randint(out[-1][1], out[-1][2])
        return [tuple(x) for x in out]

    def sup(self, parts):
        """the total range"""
        i, _, _, s = parts[0]
        if len({x[0] for x in parts}) > 1:
            return parts
        a = min(x[1] for x in parts)
        b = max(x[2] for x in parts)
        return [(i, max(0, a - self.r.randint(0, 3)), b, s)]

    def gene(self, k, ref=False):
        f = [x for x in ('locus "g%d"' % k, 'desc "gene %d"' % k, 'syn { "s%d", "t%d" }' % (k, k), 'locus-tag "LT_%d"' % k) if self.p(.5)]
        if not ref and not f:
            f = ['locus-tag "LT_%d"' % k]
        return "gene { %s }" % ", ".join(f)

    def feat(self, data, loc, extra=()):
        parts = ["data " + data]
        if self.p(.15):
            parts.append("partial TRUE")
        parts += [x for x in extra if x.startswith("except TRUE")]
        if self.p(.15):
            parts.append('comment "note %d"' % self.r.randint(1, 3))
        order = [x for x in extra if x.startswith("product")]
        parts += order + ["location " + loc]
        for key in ("qual", "xref", "except-text"):
            parts += [x for x in extra if x.startswith(key)]
        ids = [x for x in extra if x.startswith("id ")]
        return "{ %s }" % ", ".join(ids + parts)

    def quals(self):
        q = [(n, "Q%d" % self.r.randint(1, 3)) for n in ("transcript_id", "orig_transcript_id", "orig_protein_id") if self.p(.4)]
        return ["qual { %s }" % ", ".join('{ qual "%s", val "%s" }' % x for x in q)] if q else []

    def molinfo(self, biomol):
        c = self.pick(["", "", ", completeness complete", ", completeness partial", ", completeness no-left"])
        return "molinfo { biomol %s%s }" % (biomol, c)

    def nuc(self, id, kind, length, extra_desc=()):
        r = self.r
        mol, biomol = self.pick([("dna", "genomic"), ("rna", "mRNA"), ("rna", "ncRNA"), ("dna", "genomic")]) if kind not in ("NM", "NR", "XM") else ("rna", self.pick(["ncRNA", "pre-RNA", "mRNA", "rRNA", "tRNA", "snRNA", "scRNA", "cRNA", "snoRNA", "transcribed-RNA", "tmRNA", "other"] if kind == "NR" else ["mRNA", "tmRNA", "rRNA"]))
        circ = self.p(.2)
        seq = lambda n: "".join(r.choice("ACGT") for _ in range(n))
        hexa = lambda n: "".join(r.choice("1248") for _ in range(n + n % 2))
        inst = "repr raw, mol %s, length %d%s, seq-data iupacna \"%s\"" % (mol, length, ", topology circular" if circ else "", seq(length))
        if self.p(.2):
            a = length // 3
            inst = "repr delta, mol %s, length %d%s, ext delta { literal { length %d, seq-data ncbi4na '%s'H }, literal { length %d }, literal { length %d, seq-data ncbi4na '%s'H } }" % (
                mol, length, ", topology circular" if circ else "", a, hexa(a), a, length - 2 * a, hexa(length - 2 * a))
        descr = ", ".join([self.molinfo(biomol)] + list(extra_desc))
        return "{ id { %s }, descr { %s }, inst { %s }%%s }" % (id, descr, inst), circ

    def annots(self, feats):
        if not feats:
            return ""
        self.r.shuffle(feats)
        k = self.r.randint(1, len(feats)) if self.p(.2) else len(feats)
        return ", annot { %s }" % ", ".join("{ data ftable { %s } }" % ", ".join(x) for x in (feats[:k], feats[k:]) if x)

    def prot(self, pid):
        r = self.r
        n = r.randint(20, 60)
        feats = []
        for _ in range(r.choice([0, 1, 1, 1, 2, 3])):
            a, b = (0, n - 1) if self.p(.6) else sorted(r.sample(range(n), 2))
            f = []
            if self.p(.75):
                f.append("name { %s }" % ", ".join('"%s"' % self.pick(WORDS) for _ in range(r.randint(1, 2))))
            if self.p(.3):
                f.append('desc "some description"')
            if self.p(.2):
                f.append('activity { "acts" }')
            if self.p(.3):
                f.append("processed %s" % self.pick(["preprotein", "mature", "signal-peptide"]))
            feats.append(self.feat("prot { %s }" % ", ".join(f), self.loc([(pid, a, b, "unknown")]).replace("strand unknown, ", "")))
        d = [self.molinfo("peptide")]
        if self.p(.1):
            d.append('title "given title [%s]"' % self.pick(TAX))
        return 'seq { id { %s }, descr { %s }, inst { repr raw, mol aa, length %d, seq-data ncbieaa "%s" }%s }' % (
            pid, ", ".join(d), n, "".join(r.choice(AA) for _ in range(n)), self.annots(feats))

    def nucfeats(self, segs, circ, pids):
        r = self.r
        feats = []
        ref = lambda t, k: "{ id local id %d }" % k if t else "{ data %s }" % self.gene(k, True)
        for k in range(1, r.choice([0, 1, 1, 2, 3]) + 1):
            base = self.exons(segs, circ)
            if self.p(.85):
                feats.append(self.feat(self.gene(k), self.loc(self.sup(base) if self.p(.7) else base), ["id local id %d" % k] if self.p(.6) else []))
            mrnas = [base] + ([self.exons(segs, circ)] if self.p(.3) else [])
            for m, x in enumerate(mrnas):
                if self.p(.6):
                    e = self.quals() + (["id local id %d" % (10 * k + m)] if self.p(.6) else []) + (["xref { %s }" % ref(True, k)] if self.p(.3) else [])
                    feats.append(self.feat(self.pick(["rna { type mRNA }"] * 4 + ['imp { key "V_segment" }', 'imp { key "C_region" }']), self.loc(x), e))
            for _ in range(r.choice([0, 1, 1, 2])):
                e = self.quals()
                if pids and self.p(.9):
                    e.append("product whole " + pids.pop())
                if self.p(.35):
                    xs = [ref(self.p(.6), self.pick([k, k, 10 * k, 10 * k + 1, 9])) for _ in range(r.randint(1, 2))]
                    e.append("xref { %s }" % ", ".join(xs))
                if self.p(.2):
                    e += ["except TRUE", 'except-text "%s"' % self.pick(["trans-splicing", "Low-quality sequence region", "unextendable partial coding region, x", "other"])]
                cd = "cdregion { %sframe %s, code { id 1 } }" % ("orf TRUE, " if self.p(.1) else "", self.pick(["one", "two", "three"]))
                feats.append(self.feat(cd, self.loc(self.sub(base) if self.p(.8) else self.exons(segs, circ)), e))
        while self.p(.25):
            i, n = self.pick(segs)
            parts = [(i, 0, n - 1, self.pick(["plus", "minus"]))] if self.p(.5) else self.exons(segs, circ)
            feats.append(self.feat("biosrc " + self.source(), self.loc(parts)))
        return feats

    def entry(self):
        r = self.r
        src = "source " + self.source()
        pids = [self.protid() for _ in range(r.choice([0, 1, 1, 2]))]
        prots = [self.prot(p) for p in pids]
        r.shuffle(pids)
        length = r.randint(60, 200)
        if self.p(.2):
            # segmented set
            ids = [self.nucid()[0] for _ in range(r.randint(2, 3))]
            segs = [(i, r.randint(40, 90)) for i in ids]
            main = self.nucid()[0]
            nf = self.nucfeats(segs, False, pids)
            mine = self.nucfeats([(main, sum(n for _, n in segs))], False, pids) if self.p(.3) else []
            ext = ", ".join("whole " + i if self.p(.5) else "int { from 0, to %d, id %s }" % (n - 1, i) for i, n in segs)
            whole = "seq { id { %s }, descr { %s }, inst { repr seg, mol dna, length %d, ext seg { %s } }%s }" % (
                main, self.molinfo("genomic"), sum(n for _, n in segs), ext, self.annots(mine))
            parts = ", ".join("seq { id { %s }, inst { repr raw, mol dna, length %d, seq-data iupacna \"%s\" } }" % (i, n, "".join(r.choice("ACGT") for _ in range(n))) for i, n in segs)
            nuc = "set { class segset, seq-set { %s, set { class parts, seq-set { %s } } } }" % (whole, parts)
        else:
            i, kind = self.nucid()
            body, circ = self.nuc(i, kind, length)
            nf = self.nucfeats([(i, length)], circ, pids)
            here = nf if self.p(.5) else [x for x in nf if self.p(.5)]
            nf = [x for x in nf if x not in here]
            nuc = "seq " + body % self.annots(here)
        policy = [', user { type str "FeatureFetchPolicy", data { { label str "Policy", data str "OnlyNearFeatures" } } }'] if self.p(.05) else [""]
        if not prots and "set {" not in nuc and not nf:
            return nuc.replace("descr { ", "descr { %s%s, " % (src, policy[0]), 1)
        return "set { class nuc-prot, descr { %s%s }, seq-set { %s }%s }" % (src, policy[0], ", ".join([nuc] + prots), self.annots(nf))


def run(bin, *args, **kw):
    e = dict(os.environ, BLAST_USAGE_REPORT="false")
    x = subprocess.run([bin, *args], capture_output=True, stdin=subprocess.DEVNULL, env=e, timeout=120, **kw)
    return x.returncode, x.stdout, x.stderr


def one(seed):
    g = Gen(seed)
    d = "%s/t%d" % (W, seed)
    os.makedirs(d, exist_ok=True)
    entries = [g.entry() for _ in range(ENTRIES)]
    bad = []
    count = 0
    titles = set()
    failed = 0
    for t in ("nucl", "prot"):
        # one object per file
        paths = ["%s/%d.asn" % (d, i) for i in range(len(entries))]
        for path, x in zip(paths, entries):
            with open(path, "w") as f:
                f.write("Seq-entry ::= %s\n" % x)
        out = []
        for name, b in (("n", N), ("r", P)):
            db = "%s/%s_%s" % (d, name, t)
            m = run(b + "/makeblastdb", "-in", " ".join(paths), "-input_type", "asn1_txt", "-dbtype", t, "-out", db, "-parse_seqids", "-title", "x")
            c = run(b + "/blastdbcmd", "-db", db, "-entry", "all", "-outfmt", "%i %l %t")
            err = b"\n".join(re.sub(rb" BLASTDB::[\w:]+\(\)", b"", x.split(b"Error: ")[-1]) for x in m[2].splitlines())
            out.append((m[0], err, c[0], c[1]))
        a, b = out
        failed += a[0] != 0
        la, lb = a[3].splitlines(), b[3].splitlines()
        count += len(la)
        titles |= {x.split(b" ", 2)[-1] for x in la}
        if a != b:
            if a[:3] != b[:3]:
                bad.append("seed %d %s: status/messages\n  N %r\n  R %r" % (seed, t, a[:3], b[:3]))
            for x, y in zip(la, lb):
                if x != y:
                    bad.append("seed %d %s\n  N %s\n  R %s" % (seed, t, x.decode(), y.decode()))
            if len(la) != len(lb):
                bad.append("seed %d %s: %d and %d sequences" % (seed, t, len(la), len(lb)))
    return count, bad, titles, failed


if __name__ == "__main__":
    N, P, W = sys.argv[1:4]
    FILES, ENTRIES, SEED = (int(x) for x in (sys.argv[4:] + ["24", "30", "1"][len(sys.argv) - 4:]))
    os.makedirs(W, exist_ok=True)
    with ThreadPoolExecutor(8) as ex:
        res = list(ex.map(one, range(SEED, SEED + FILES)))
    bad = [x for r in res for x in r[1]]
    print("%d sequences, %d different titles, %d differences" % (sum(r[0] for r in res), len(set().union(*(r[2] for r in res))), len(bad)))
    kinds = ["gene product", "LOW QUALITY", " LT_", ", mRNA", "precursorRNA", ", ncRNA", " cds", "clone", "unnamed protein", "hypothetical protein", "transcript variant", "partial", "CG1234-RA", "open reading", "Unknown"]
    seen = [t.decode() for r in res for t in r[2]]
    print("titles with " + ", ".join("%s: %d" % (k, sum(k in t for t in seen)) for k in kinds))
    print("%d databases not made" % sum(r[3] for r in res))
    for x in bad[:int(os.environ.get("LIMIT", "25"))]:
        print(x)
