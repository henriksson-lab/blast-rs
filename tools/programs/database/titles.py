#!/usr/bin/python3 -I
"""Titles made from features: random ASN.1 entries without titles, through makeblastdb and blastdbcmd of both versions.

usage: titles.py <NCBI bin dir> <our bin dir> <work dir> [files] [entries per file] [first seed]

With AUTODEF=1 the entries have a user object AutodefOptions, by which CAutoDef makes the title.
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


FLAGS = ["LeaveParenthetical", "SpecifyNuclearProduct", "UseLabels", "AllowModAtEndOfTaxname", "DoNotApplyToSp", "DoNotApplyToNr", "DoNotApplyToCf",
         "DoNotApplyToAff", "IncludeCountryText", "KeepAfterSemicolon", "AltSpliceFlag", "SuppressLocusTags", "SuppressAlleles", "GeneClusterOppStrand",
         "SuppressFeatureAltSplice", "SuppressMobileElementSubfeatures", "KeepExons", "KeepIntrons", "KeepRegulatoryFeatures", "KeepPromoters", "UseFakePromoters",
         "KeepLTRs", "Keep3UTRs", "Keep5UTRs", "KeepuORFs", "KeepMobileElements", "KeepPrecursorRNA", "KeepRepeatRegion", "KeepMiscRecomb", "UseNcRNAComment",
         "SuppressMiscFeatureSubfeatures", "KeepMisc_recomb", "Unknown thing"]
ORGMODS = ["strain", "isolate", "serotype", "cultivar", "specimen-voucher", "nat-host", "variety", "sub-species", "culture-collection", "ecotype", "breed", "old-name", "type-material"]
SUBSRCS = ["clone", "country", "chromosome", "map", "haplotype", "plasmid-name", "segment", "endogenous-virus-name", "isolation-source", "clone-lib", "transgenic", "tissue-type", "note"]
ORGANELLES = ["mitochondrion", "mitochondrial", "Chloroplast", "plastid", "apicoplast", "nucleomorph", "macronuclear", "bad", "kinetoplast", "chromoplast"]
ATAX = ["Homo sapiens", "Aus bus", "aus bus", "Aus sp. 7", "Aus f. sp. bus", "Aus cf. bus", "Aus nr. bus", "Aus aff. bus", "Aus bus (Cus 1900)", "Aus bus S1", "Aus bus iso2 x",
        "Human immunodeficiency virus 1", "Human immunodeficiency virus type 2", "HIV-1", "Influenza A virus", "Influenza A virus (S1(H1N1))", "Influenza B virus", "Influenza C virus (x)",
        "Influenza D virus", "Trypanosoma brucei", "9 bus"]
SPACERS = ["internal transcribed spacer 1", "internal transcribed spacer 2", "external transcribed spacer", "18S ribosomal RNA", "28S ribosomal RNA gene", "5.8S ribosomal RNA", "16S-23S ribosomal RNA intergenic spacer",
           "tRNA-Ala (trnA)", "tRNA-Ile", "tRNA-Ile gene", "intergenic spacer", "foo intergenic spacer region", "internal transcribed spacer 1 region", "trnA-trnI intergenic spacer", "intergenic spacer region", "junk"]
TRNA = ["tRNA-Leu (trnL)", "trnL-trnF intergenic spacer", "tRNA-Phe (trnF)", "trnF-trnA intergenic spacer", "tRNA-Ala", "trnA-trnI intergenic spacer", "tRNA-Ile (trnI)"]
PHRASES = ["control region", "D-loop", "tRNA-Pro (trnP)", "tRNA-Phe gene", "tRNA-Thr", "12S ribosomal RNA", "nonsense", "tRNA-pro"]
MISC = ["similar to kinase; x", "contains foo sequence", "similar to GenBank Accession Number X1 similar to bar", "nonfunctional ligase due to frameshift", "control region", "Control region; x",
        "abc gene cluster; x", "gene locus", "HLA gene locus and more", "contains promoter and 5' UTR", "nontranscribed spacer", "contains 5S ribosomal RNA and nontranscribed spacer", "some note", "region x sequence; more",
        "similar to X-like, alternatively spliced", "contains atpB-rbcL intergenic spacer", "intergenic spacer and x", "intergenic spacer A; b", "may contain x intergenic spacer", "atpB intergenic spacer region"]


class AutoGen(Gen):
    def text(self, name):
        x = "%s %s" % (name[:4], self.pick(["1", "2", "alpha"]))
        return x + self.pick(["", "", "; more", ": part", " (y)"])

    def orgmod(self, t):
        v = {"strain": ["S1", "S2; x", "S1"], "isolate": ["iso2", "iso3"], "serotype": ["H1N1", "H3N2; y"], "specimen-voucher": ["personal:V1", "V2:3"]}.get(t) or [self.text(t)]
        return '{ subtype %s, subname "%s" }' % (t, self.pick(v))

    def subsrc(self, t):
        v = {"country": ["USA: Ohio", "Sweden"], "plasmid-name": ["pX", "unnamed", "Unnamed"], "transgenic": [""], "segment": ["4"], "note": ["minicircle A; b maxicircle", "macronuclear", "micronuclear", "x"]}.get(t) or [self.text(t)]
        return '{ subtype %s, name "%s" }' % ("other" if t == "note" else t, self.pick(v))

    def source(self, tax=None):
        r = self.r
        o = []
        if self.p(.9995):
            o.append('taxname "%s"' % self.pick(ATAX + ["Aus bus"] * 10))
        else:
            o.append('common "bus"')
        n = []
        if self.p(.7):
            m = [self.orgmod(t) for t in r.sample(ORGMODS, r.randint(1, 5))]
            if self.p(.15):
                m.append('{ subtype other, subname "%s" }' % self.pick(["type strain of Aus bus", "Type Strain Of x; minicircle 7", "z"]))
            n.append("mod { %s }" % ", ".join(m))
        if self.p(.2):
            n.append('div "%s"' % self.pick(["VRL", "INV", "vrl"]))
        if n:
            o.append("orgname { %s }" % ", ".join(n))
        g = "genome %s, " % self.pick(["mitochondrion", "chloroplast", "plasmid", "genomic", "chromosome", "chromosome", "nucleomorph", "plastid", "macronuclear", "apicoplast"]) if self.p(.3) else ""
        if self.p(.1):
            g += "origin mut, "
        sub = ", subtype { %s }" % ", ".join(self.subsrc(t) for t in r.sample(SUBSRCS, r.randint(1, 5))) if self.p(.7) else ""
        return "{ %sorg { %s }%s }" % (g, ", ".join(o), sub)

    def options(self):
        r = self.r
        f = ['{ label str "%s", data bool %s }' % (x if self.p(.9) else x.upper(), self.pick(["TRUE", "TRUE", "TRUE", "FALSE"])) for x in r.sample(FLAGS, r.choice([0, 1, 2, 3, 5, 8, 15]))]
        S = lambda k, v: f.append('{ label str "%s", data str "%s" }' % (k, v))
        L = lambda k, v: '{ label str "%s", num %d, data strs { %s } }' % (k, len(v), ", ".join('"%s"' % x for x in v))
        if self.p(.25):
            S("FeatureListType", self.pick(["List All Features", "Complete Sequence", "Complete Genome", "Partial Sequence", "Partial Genome", "Sequence", "sequence", "Whole Genome Shotgun Sequence", "?"]))
        if self.p(.4):
            S("MiscFeatRule", self.pick(["Delete", "NoncodingProductFeat", "CommentFeat", "commentfeat", "?"]))
        if self.p(.3):
            S("HIVRule", self.pick(["PreferClone", "PreferIsolate", "WantBoth", "?"]))
        if self.p(.2):
            S("ProductFlag", self.pick(ORGANELLES))
        if self.p(.2):
            S("NuclearCopyFlag", self.pick(ORGANELLES))
        if self.p(.1):
            f.append(self.pick(['{ label str "SuppressedFeatures", data str "All" }', L("SuppressedFeatures", ["mRNA", "exon"]), L("SuppressedFeatures", ["mat_peptide_aa", "gene", "what"]), L("SuppressedFeatures", ["CDS"])]))
        if self.p(.05):
            S("CustomFeatureClause", self.pick(["my clause.", ", odd clause", "  "]))
        if self.p(.2):
            f.append('{ label str "MaxMods", data int %d }' % r.randint(0, 3))
        if self.p(.7):
            t = []
            if self.p(.8):
                t.append(L("SubSources", r.sample(SUBSRCS, r.randint(1, 5)) + (["zzz"] if self.p(.05) else [])))
            if self.p(.8):
                t.append(L("OrgMods", r.sample(ORGMODS, r.randint(1, 5)) + (["zzz"] if self.p(.05) else [])))
            if t:
                r.shuffle(t)
                f.append('{ label str "ModifierList", num %d, data fields { %s } }' % (len(t), ", ".join(t)))
        r.shuffle(f)
        return 'user { type str "%s", data { %s } }' % ("AutodefOptions" if self.p(.95) else "autodefoptions", ", ".join(f) or '{ label str "x", data bool TRUE }')

    def human_str(self):
        f = [("StructuredCommentPrefix", "##HumanSTR-START##" if self.p(.9) else "##x##"), ("STR locus name", "D1S1"), ("Length-based allele", "12"), ("Bracketed repeat", "[ATCT]12"),
             ("Flanking region", "rs1 rs2"), ("Sequencing assay code", "A7"), ("Bracketed record seq.", "[ACT]3")]
        f = [x for x in f if self.p(.8)]
        return 'user { type str "StructuredComment", data { %s } }' % ", ".join('{ label str "%s", data str "%s" }' % x for x in f or [("a", "b")])

    def q(self, **kw):
        return "qual { %s }" % ", ".join('{ qual "%s", val "%s" }' % (k, v) for k, v in kw.items())

    def f(self, data, loc, comment=None, qual=None, more=(), partial=None):
        x = [m for m in more if m.startswith("id ")] + ["data " + data]
        if partial if partial is not None else self.p(.15):
            x.append("partial TRUE")
        if comment is None and self.p(.12):
            comment = self.pick(["alternatively spliced", "note 1; x", "a note"])
        if comment:
            x.append('comment "%s"' % comment)
        x += [m for m in more if m.startswith("product ")]
        x.append("location " + loc)
        if qual is None and self.p(.03):
            qual = self.q(pseudogene="unknown")
        if qual:
            x.append(qual)
        x += [m for m in more if m.startswith("xref ")]
        x += [m for m in more if m.startswith("dbxref ")]
        if self.p(.06):
            x.append("pseudo %s" % self.pick(["TRUE", "FALSE"]))
        return "{ %s }" % ", ".join(x)

    def imp(self, key, loc, **kw):
        return self.f('imp { key "%s" }' % key, loc, **kw)

    def near(self, segs):
        i, n = self.pick(segs)
        a, b = sorted(self.r.sample(range(n), 2))
        return [(i, a, b, self.pick(["plus", "plus", "minus", "unknown"]))]

    def onefeat(self, segs):
        r = self.r
        k = self.pick(["exons", "intron", "3'UTR", "5'UTR", "regulatory", "repeat_region", "mobile", "misc", "misc", "misc", "rna", "rna", "rna", "D-loop", "operon", "LTR", "satellite", "misc_recomb",
                       "virus", "precursor_RNA", "variation", "promoter", "region", "list"])
        l = lambda: self.loc(self.near(segs) if self.p(.8) else [(i, 0, n - 1, "plus") for i, n in segs[:1]])
        if k == "exons":
            i, n = self.pick(segs)
            m = r.randint(1, 5)
            c = sorted(r.sample(range(n), 2 * m))
            s = self.pick(["plus", "minus"])
            nums = list(range(1, m + 1))
            out = []
            for j in range(m):
                num = self.pick([str(nums[j])] * 6 + ["1a", "2", " "])
                out.append(self.imp("exon", self.loc([(i, c[2 * j], c[2 * j + 1], s)]), qual=self.q(number=num) if self.p(.9) else None, comment="alternatively spliced" if self.p(.2) else None))
            return out
        if k in ("intron", "3'UTR", "5'UTR", "D-loop", "LTR", "precursor_RNA", "promoter"):
            c = self.pick(["LTR 5", "x LTR", "y"]) if k == "LTR" and self.p(.7) else None
            return [self.imp(k, l(), comment=c, qual=self.q(number="1") if k == "intron" and self.p(.5) else None)]
        if k == "regulatory":
            return [self.imp(k, l(), qual=self.q(regulatory_class=self.pick(["promoter", "promoter", "enhancer", "TATA_box", " "])))]
        if k == "repeat_region":
            q = self.pick([None, self.q(rpt_family="Alu"), self.q(rpt_type="long_terminal_repeat"), self.q(rpt_type="LONG_Terminal_repeat", rpt_family="copia"), self.q(insertion_seq="IS1"), self.q(insertion_seq="unnamed"),
                           self.q(endogenous_virus="EV1"), self.q(endogenous_virus="unnamed")])
            return [self.imp(k, l(), qual=q, comment=self.pick([None, "z LTR", "B1"]))]
        if k == "satellite":
            return [self.imp("repeat_region", l(), qual=self.q(satellite=self.pick(["microsatellite:A1", "minisatellite", "satellite X; y", "Z9", "microsatellite DNA"])))]
        if k == "mobile":
            v = self.pick(["transposon:Tn1", "transposon", "other:foo", "SINE:Alu", "LINE", "MITE:x-MITE", "integron:In1", "integron", "retrotransposon-like x", "abc transposon", "abc transposon def", "P-element:unnamed",
                           "insertion sequence:IS5", "non-LTR retrotransposon:x", "", "superintegron: q "])
            return [self.imp("mobile_element", l(), qual=self.q(mobile_element_type=v))]
        if k == "misc":
            return [self.imp("misc_feature", l(), comment=self.pick(MISC))]
        if k == "list":
            j = r.randint(0, len(TRNA) - 1)
            c = self.pick([lambda: r.sample(SPACERS, r.randint(1, 4)), lambda: SPACERS[:r.randint(1, 5)], lambda: TRNA[j:j + r.randint(1, 4)], lambda: r.sample(PHRASES, r.randint(1, 3))])()
            t = (", ".join(c[:-1]) + self.pick([", and ", " and ", ","]) + c[-1]) if len(c) > 1 else c[0]
            t = self.pick(["", "contains ", "may contain "]) + t + self.pick(["", "", "; more"])
            return [self.pick([lambda: self.imp("misc_feature", l(), comment=t), lambda: self.f('rna { type %s%s }' % (self.pick(["other", "miscRNA", "rRNA"]), self.pick(["", ', ext name "misc_RNA"', ', ext name "%s"' % t])), l(), comment=t)])()]
        if k == "rna":
            t = self.pick(['type tRNA, ext tRNA { aa ncbieaa %d }' % self.pick([65, 76, 70]), 'type rRNA, ext name "16S ribosomal RNA"', 'type rRNA, ext name "5S ribosomal RNA"', "type rRNA", "type tmRNA", 'type premsg', 'type premsg, ext name "pre"',
                           'type ncRNA, ext gen { class "miRNA", product "mir-1" }', 'type ncRNA, ext gen { class "antisense_RNA" }', 'type ncRNA, ext gen { class "other" }', 'type ncRNA, ext name "ncRNA"', 'type ncRNA', 'type snRNA, ext name "U1"',
                           'type snoRNA', 'type miscRNA, ext gen { product "misc product" }', 'type other, ext name "some RNA"', 'type mRNA, ext name "kinase"'])
            return [self.f("rna { %s }" % t, l())]
        if k == "operon":
            return [self.imp(k, l(), qual=self.q(operon="lac"))]
        if k == "misc_recomb":
            return [self.imp(k, l(), qual=self.pick([None, self.q(recombination_class="mitotic")]))]
        if k == "virus":
            return [self.f("biosrc { org { taxname \"V\" }, subtype { { subtype endogenous-virus-name, name \"%s\" } } }" % self.pick(["ERV1", "unnamed"]), l())]
        if k == "variation":
            return [self.imp(k, l(), more=['dbxref { { db "dbSNP", tag %s } }' % self.pick(['str "rs77"', "id 78"])])]
        return [self.f('region "R"', l())]

    def gene_(self, k):
        f = ['locus "g%d"' % k] if self.p(.8) else []
        if self.p(.25):
            f.append('allele "%s"' % self.pick(["-a1", "a2", "G%dx" % k]))
        if self.p(.2):
            f.append(self.pick(['desc "gene product %d"' % k, 'desc "g%d"' % k, 'desc "unknown"']))
        if self.p(.08):
            f.append("pseudo TRUE")
        if self.p(.4) or not f:
            f.append('locus-tag "LT_%d"' % k)
        return "gene { %s }" % ", ".join(f)

    def aprot(self, pid, name):
        r = self.r
        n = r.randint(20, 40)
        fs = ["{ data prot { name { \"%s\" } }, location int { from 0, to %d, id %s } }" % (name, n - 1, pid)] if self.p(.95) else []
        if self.p(.3):
            for _ in range(self.pick([1, 1, 2])):
                fs.append('{ data prot { name { "mat pep" }, processed mature }, location int { from 3, to 9, id %s } }' % pid)
        if self.p(.08):
            fs.append('{ data prot { processed signal-peptide }, location int { from 0, to 2, id %s } }' % pid)
        return 'seq { id { %s }, descr { %s }, inst { repr raw, mol aa, length %d, seq-data ncbieaa "%s" }%s }' % (pid, self.molinfo("peptide"), n, "".join(r.choice(AA) for _ in range(n)), self.annots(fs))

    def nucfeats(self, segs, circ, pids):
        r = self.r
        feats = []
        names = ["kinase", "ligase isoform A", "ligase isoform B", "ligase", "ligase, splice variant 2", "ligase, splice variant 1", "uORF", "x leader peptide", "mitochondrial ATPase", "plastid x", "chloroplast y", "hypothetical protein"]
        for k in range(1, r.choice([0, 1, 1, 1, 2, 3]) + 1):
            base = self.exons(segs, circ)
            if self.p(.8):
                feats.append(self.f(self.gene_(k), self.loc(self.sup(base)), more=["id local id %d" % k] if self.p(.4) else []))
            for _ in range(r.choice([0, 0, 1, 1, 2])):
                x = self.exons(segs, circ) if self.p(.2) else base
                name = self.pick(names)
                if self.p(.5):
                    feats.append(self.f('rna { type mRNA%s }' % (', ext name "%s"' % name if self.p(.8) else ""), self.loc(self.sup(x) if self.p(.3) else x)))
                more = []
                if self.p(.85):
                    pid = self.protid()
                    pids.append(self.aprot(pid, name))
                    more.append("product whole " + pid)
                if self.p(.2):
                    more.append("xref { { %s } }" % self.pick(["data gene { }", "data " + self.gene_(k), "id local id %d" % k]))
                y = x if self.p(.6) else self.sub(x)
                feats.append(self.f("cdregion { frame one, code { id 1 } }", self.loc(y), more=more, comment=self.pick([None] * 5 + ["pseudo thing; x"])))
                if self.p(.3) and len(y) > 1:
                    y = sorted(y, key=lambda z: z[1])
                    for a, b in zip(y, y[1:]):
                        if a[0] == b[0] and a[2] + 1 < b[1]:
                            feats.append(self.imp("intron", self.loc([(a[0], a[2] + 1, b[1] - 1, a[3])]), qual=self.q(number="2")))
                if self.p(.3):
                    for j, a in enumerate(y):
                        feats.append(self.imp("exon", self.loc([a]), qual=self.q(number=str(j + 1))))
                if self.p(.25):
                    a = min(y, key=lambda z: z[1])
                    if a[1] > 1:
                        feats.append(self.imp("regulatory", self.loc([(a[0], 0, a[1] - 1, a[3])]), qual=self.q(regulatory_class="promoter")))
        for _ in range(r.choice([0, 0, 0, 1, 1, 2, 3, 6])):
            feats += self.onefeat(segs)
        if self.p(.03):
            feats = [self.f(*x) for x in [('rna { type rRNA, ext name "5S ribosomal RNA" }', self.loc(self.near(segs)), "")] * r.randint(1, 3)] + [self.imp("misc_feature", self.loc(self.near(segs)), comment="nontranscribed spacer")] * r.randint(0, 1)
        if self.p(.02):
            feats += [self.f(self.gene_(j), self.loc(self.near(segs))) for j in range(r.randint(95, 106))]
        return feats

    def descr(self):
        d = [self.options()]
        if self.p(.95):
            d.append("source " + self.source())
        if self.p(.06):
            d.append(self.human_str())
        if self.p(.08):
            d.append('genbank { keywords { "a", "%s" } }' % self.pick(["TPA:inferential", "tpa:experimental", "TPA"]))
        self.r.shuffle(d)
        return d

    def entry(self):
        r = self.r
        prots = []
        length = r.randint(60, 200)
        d = self.descr()
        if self.p(.12):
            ids = [self.nucid()[0] for _ in range(r.randint(2, 3))]
            segs = [(i, r.randint(40, 90)) for i in ids]
            main = self.nucid()[0]
            total = sum(n for _, n in segs)
            nf = self.nucfeats(segs, False, prots) + (self.nucfeats([(main, total)], False, prots) if self.p(.5) else [])
            r.shuffle(nf)
            whole = "seq { id { %s }, descr { %s }, inst { repr seg, mol dna, length %d, ext seg { %s } } }" % (
                main, self.molinfo("genomic"), total, ", ".join("whole " + i if self.p(.5) else "int { from 0, to %d, id %s }" % (n - 1, i) for i, n in segs))
            parts = ", ".join("seq { id { %s }, inst { repr raw, mol dna, length %d, seq-data iupacna \"%s\" } }" % (i, n, "".join(r.choice("ACGT") for _ in range(n))) for i, n in segs)
            nuc = "set { class segset, seq-set { %s, set { class parts, seq-set { %s } } } }" % (whole, parts)
        else:
            i, kind = self.nucid()
            body, circ = self.nuc(i + (", " + self.nucid()[0] if self.p(.2) else ""), kind, length)
            if self.p(.05):
                body = re.sub(r"(molinfo { biomol [\w-]+)", r"\1, tech tsa", body, count=1)
            nf = self.nucfeats([(i, length)], circ, prots)
            here = [] if prots and self.p(.7) else nf
            nf = [x for x in nf if x not in here]
            nuc = "seq " + body % self.annots(here)
            if not prots and not nf:
                return nuc.replace("descr { ", "descr { %s, " % ", ".join(d), 1)
        cls = "gen-prod-set" if self.p(.15) else "nuc-prot"
        return "set { class %s, descr { %s }, seq-set { %s }%s }" % (cls, ", ".join(d), ", ".join([nuc] + prots), self.annots(nf))


def run(bin, *args, **kw):
    e = dict(os.environ, BLAST_USAGE_REPORT="false")
    x = subprocess.run(["/usr/bin/sandbox-exec", "-p", "(version 1)(allow default)(deny network*)", bin, *args], capture_output=True, stdin=subprocess.DEVNULL, env=e, timeout=120, **kw)
    return x.returncode, x.stdout, x.stderr


def one(seed):
    g = (AutoGen if os.environ.get("AUTODEF") else Gen)(seed)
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
            err = b"\n".join(re.sub(rb" BLASTDB::[\w:]+\(\)", b"", x.split(b"Error: ")[-1]).replace(b") - C", b") C") for x in m[2].splitlines())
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
    if os.environ.get("AUTODEF"):
        kinds = sorted({"exon", "intron", "intergenic spacer", "and ", "nuclear", "complete cds", "genes", "alternatively spliced", "promoter region", "3' UTR", "satellite", "transposon", "D-loop", "allele", ";", "pseudogene", "operon", "gene cluster", "TSA:", "TPA", "HIV-1", "clone", "through", "non-coding", "LTR", "5S", "genomic sequence", "LT_", "endogenous virus"})
    seen = [t.decode() for r in res for t in r[2]]
    print("titles with " + ", ".join("%s: %d" % (k, sum(k in t for t in seen)) for k in kinds))
    print("%d databases not made" % sum(r[3] for r in res))
    for x in bad[:int(os.environ.get("LIMIT", "25"))]:
        print(x)
