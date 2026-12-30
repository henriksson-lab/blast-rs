"""Random annotations that are tables (Seq-table), or refer to the annotations of another region (Seq-annot.locs)."""
import os, struct

here = os.path.dirname(os.path.abspath(__file__))


def bitvectors():
    """the serialized vectors of tests/data/bitset.bin, see tools/bitset/gen.cpp"""
    data = open(here + "/../../tests/data/bitset.bin", "rb").read()
    out, i = [], 0
    while i < len(data):
        size, n = struct.unpack_from("<II", data, i)
        i += 8 + 8 * n
        k, = struct.unpack_from("<I", data, i)
        if k < 3000:
            out.append((size, data[i + 4:i + 4 + k]))
        i += 4 + k
    return out


BITS = bitvectors()
# names of members of a feature, with the kinds of values that fit
ANY = [("title", "s"), ("comment", "s"), ("except", "b"), ("pseudo", "b"), ("except-text", "s"), ("id.local.id", "i"), ("id.local.str", "s"), ("exp-ev", "i"), ("data.gene.locus", "s"),
       ("data.gene.locus-tag", "s"), ("data.gene.pseudo", "b"), ("data.rna.type", "i"), ("data.imp.key", "s"), ("data.imp.descr", "s"), ("data.region", "s"), ("data.site", "i"), ("data.prot.desc", "s"),
       ("data.prot.name.E", "s"), ("ext.type.str", "s"), ("ext.class", "s"), ("ext.data.E.score", "irs"), ("cit.pub.E.pmid", "i"), ("data.cdregion.orf", "b"), ("data.cdregion.frame", "i"),
       ("no-such", "s"), ("data", "i"), ("data.gene", "is"), ("xref.id.local.id", "i"), ("support.experiment.E.explanation", "s"), ("data.comment", "i")]
IDS = {0: "loc", 1: "loc.id", 2: "loc.gi", 3: "loc.int.from", 4: "loc.int.to", 5: "loc.strand", 6: "loc.int.fuzz-from.lim", 7: "loc.int.fuzz-to.lim"}


class Tables:
    """`g` is the generator of the features"""

    def __init__(self, g):
        self.g, self.r, self.p, self.pick = g, g.r, g.p, g.pick

    # values

    def octets(self, data):
        return "'%s'H" % bytes(data).hex().upper()

    def ints(self, values):
        """these numbers in one of the encodings"""
        r = self.r
        kinds = ["int", "int", "int2", "int8", "delta", "scaled"]
        if all(-128 <= x < 128 for x in values):
            kinds.append("int1")
        if all(x in (0, 1) for x in values):
            kinds += ["bit"] * 3
        kind = self.pick(kinds)
        plain = lambda v: "{ %s }" % ", ".join(str(x) for x in v)
        if kind == "delta":
            return "int-delta " + self.ints([x - y for x, y in zip(values, [0] + values)])
        if kind == "scaled":
            mul, add = self.pick([1, 2, 3, -1]), r.randint(-5, 5)
            if any((x - add) % mul for x in values):
                mul = 1
            lim = ", min %d, max %d" % (min(values), max(values)) if values and self.p(.3) else ""
            return "int-scaled { mul %d, add %d, data %s%s }" % (mul, add, self.ints([(x - add) // mul for x in values]), lim)
        if kind == "int1":
            return "int1 " + self.octets(x & 255 for x in values)
        if kind == "bit":
            return "bit " + self.octets(self.bits([i for i, x in enumerate(values) if x], len(values)))
        return kind + " " + plain(values)

    def bits(self, rows, n):
        out = bytearray((n + 7) // 8)
        for i in rows:
            out[i // 8] |= 128 >> i % 8
        return out

    def bitvector(self):
        size, data = self.pick(BITS)
        return "{ size %d, data %s }" % (size if self.p(.9) else self.r.randint(0, size), self.octets(data))

    def real(self):
        return "{ %d, 10, %d }" % (self.r.randint(-999, 999), self.r.randint(-3, 2))

    def string(self):
        return '"%s"' % self.pick(["a", "b", "note 1", "note 2", "", "gene", "ZZ top", "x" * 30])

    def index(self, k):
        return "{ %s }" % ", ".join(str(self.r.randint(-1 if self.p(.05) else 0, k)) for _ in range(self.count))

    def values(self, kind):
        """random values for `self.count` rows"""
        r, n = self.r, self.count
        many = lambda f: "{ %s }" % ", ".join(f() for _ in range(n))
        if kind == "b":
            if self.p(.2):
                return "bit-bvector " + self.bitvector()
            return self.ints([r.randint(0, 1) for _ in range(n)])
        if kind == "i":
            return self.ints([r.randint(-9, 250) if self.p(.3) else r.randint(0, 5) for _ in range(n)])
        if kind == "r":
            if self.p(.3):
                return "real-scaled { mul %s, add %s, data %s }" % (self.real(), self.real(), self.values(self.pick("ri")))
            return "real " + many(self.real)
        if kind == "o":
            some = lambda: self.octets(r.randrange(256) for _ in range(r.randint(0, 4)))
            if self.p(.4):
                k = r.randint(1, 3)
                return "common-bytes { bytes { %s }, indexes %s }" % (", ".join(some() for _ in range(k)), self.index(k - 1 if self.p(.9) else k))
            return "bytes " + many(some)
        if kind == "s":
            if self.p(.5):
                k = r.randint(1, 3)
                return "common-string { strings { %s }, indexes %s }" % (", ".join(self.string() for _ in range(k)), self.index(k - 1 if self.p(.9) else k))
            return "string " + many(self.string)
        if kind == "d":
            return "id " + many(lambda: self.pick(self.segs)[0])
        return "loc " + many(self.loc)

    def single(self, kind):
        r = self.r
        if kind == "b":
            return self.pick(["bit TRUE", "bit FALSE", "int 1"])
        if kind == "i":
            return self.pick(["int %d", "int %d", "int8 %d"]) % r.randint(0, 5)
        if kind == "r":
            return "real " + self.real()
        if kind == "o":
            return "bytes 'AB01'H"
        if kind == "s":
            return "string " + self.string()
        if kind == "d":
            return "id " + self.pick(self.segs)[0]
        return "loc " + self.loc()

    def loc(self):
        return self.g.loc(self.g.exons(self.segs, False))

    # columns

    def head(self, id, name, both=False):
        """a column can have a number, a name, or both"""
        parts = []
        if self.p(.1):
            parts.append('title "t"')
        kind = r = self.r.randint(0, 2)
        if id is not None and (kind != 1 or name is None):
            parts.append("field-id %d" % id)
        if name is not None and (kind != 0 or both or id is None):
            parts.append('field-name "%s"' % name)
        return "header { %s }" % ", ".join(parts)

    def sparse(self):
        """rows that have values, and the count of them"""
        r, n = self.r, self.rows
        rows = [i for i in range(n) if self.p(.6)]
        kind = r.randint(0, 4)
        self.count = len(rows)
        if kind == 0:
            return "indexes { %s }" % ", ".join(map(str, rows))
        if kind == 1:
            return "indexes-delta { %s }" % ", ".join(str(x - y) for x, y in zip(rows, [0] + rows))
        if kind < 4:
            return "bit-set " + self.octets(self.bits(rows, n + (r.randint(0, 9) if self.p(.2) else 0)))
        self.count = n
        return "bit-set-bvector " + self.bitvector()

    def column(self, head, kind, data=None):
        """a column with random values, unless these are given; it can have values only for some rows"""
        self.count = self.rows
        if data is None and self.p(.15):
            return "{ %s, default %s }" % (head, self.single(kind))
        parts = [head]
        sparse = self.sparse() if data is None and self.p(.35) else None
        if data is None and self.p(.05):
            # the wrong kind, too many, or not enough
            kind = self.pick("birsodl")
            self.count = max(0, self.count + self.r.randint(-2, 1))
        if data is not None or self.p(.93):
            parts.append("data " + (data or self.values(kind)))
        if sparse:
            parts.append("sparse " + sparse)
        if data is None and self.p(.3):
            parts.append("default " + self.single(kind))
        if sparse and self.p(.4):
            parts.append("sparse-other " + self.single(kind))
        return "{ %s }" % ", ".join(parts)

    def location(self, prefix, base, segs):
        """columns of a location or a product"""
        r, n = self.r, self.rows
        head = lambda k, name=None: self.head(base + k, prefix + (name or IDS[k][3:]))
        self.segs, keep = segs, self.segs
        out = []
        kind = r.random()
        if kind < .25:
            out.append(self.column(head(0), "l"))
        else:
            seg, length = self.pick(segs)
            if self.p(.6):
                rows = [(seg, length)] * n
                out.append("{ %s, default id %s }" % (head(1), seg))
            else:
                rows = [self.pick(segs) for _ in range(n)]
                out.append(self.column(head(1, self.pick([".id", ".int.id", ".pnt.id"])), "d", "id { %s }" % ", ".join(x[0] for x in rows)))
            if kind < .9:
                ranges = [sorted((r.randrange(x[1]), r.randrange(x[1]))) for x in rows]
                out.append(self.column(head(3, self.pick([".int.from", ".pnt.point"])), "i", self.ints([x[0] for x in ranges])))
                if self.p(.8):
                    out.append(self.column(head(4), "i", self.ints([x[1] for x in ranges])))
                if self.p(.7):
                    if self.p(.6):
                        out.append(self.column(head(5, self.pick([".strand", ".int.strand"])), "i", self.ints([self.pick([0, 1, 1, 2, 2, 3]) for _ in range(n)])))
                    else:
                        out.append("{ %s, default int %d }" % (head(5), r.randint(0, 2)))
                for k in (6, 7):
                    if self.p(.2):
                        out.append(self.column(head(k), "i"))
        if self.p(.03):
            out.append(self.column(head(r.randint(0, 9), ".x"), "i"))
        self.segs = keep
        return out

    EXT = '{ header { field-name "E.y" }, default int 1 }, '

    def more(self):
        """another member of the features"""
        named = lambda kind, id: self.column(self.head(id, "%s.%s" % (kind, self.pick(["a", "b", "score", "a.b", "a.b.c", "x"])), True), self.pick("irsob" if kind == "E" else "iss" if kind == "D" else "sssi"))
        kind = self.r.randint(0, 9)
        if kind == 0:
            return self.column(self.head(22, "partial"), "b")
        if kind == 1:
            return self.column(self.head(None, "disabled"), "b")
        if kind == 2:
            return self.column(self.head(23, "comment"), "s")
        if kind == 3:
            return self.column(self.head(30, "data.imp.key"), "s")
        if kind == 4:
            return self.column(self.head(31, "data.region"), "s")
        if kind == 5:
            return named("E", 25)
        if kind == 6:
            return self.pick([lambda: named("Q", 26), lambda: named("Q", 26), lambda: named("D", 27)])()
        if kind == 7:
            return self.EXT + self.column(self.head(40, "ext.type"), self.pick("is"))
        name, kinds = self.pick(ANY)
        # these need other members; the original can't write the feature without, and here they have a default
        prefix = self.EXT if name.startswith("ext.") else '{ header { field-id 30 }, default string "k" }, ' if name == "data.imp.descr" else ""
        return prefix + self.column(self.head(self.pick([None, None, None, 24, 32, 41, 99]), name, True), self.pick(kinds))

    def table(self, segs, products):
        r = self.r
        self.segs, self.rows = segs, r.randint(0, 9) if self.p(.9) else 40
        ftype = self.pick([1, 3, 5, 5, 8, 8, 9, 10, 10, 14, 20])
        # subtypes as numbers, mostly of this type
        sub = {1: [1], 3: [3], 5: [10, 11, 12, 13], 8: [19, 19, 30, 39, 71], 9: [83], 10: [84]}.get(ftype, [])
        subtype = ", feat-subtype %d" % (self.pick(sub) if sub and self.p(.8) else r.randint(0, 107)) if self.p(.5) else ""
        if self.p(.03):
            ftype = self.pick([0, 23, -1])
        columns = self.location("loc", 0, segs)
        if products and self.p(.3):
            columns += self.location("product", 10, products)
        columns += [self.more() for _ in range(r.choice([0, 1, 1, 2, 3, 5]))]
        if self.p(.05):
            columns.append('{ header { field-name "Seq-table location" }, default loc %s }' % self.loc())
        r.shuffle(columns)
        return "{ data seq-table { feat-type %d%s, num-rows %d, columns { %s } } }" % (ftype, subtype, self.rows, ", ".join(columns))

    def sorted(self, segs):
        """one entry of the index for the whole table"""
        r = self.r
        self.segs = segs
        seg, length = max(segs, key=lambda x: x[1])
        n = self.rows = r.randint(1, 40)
        longest = max(1, length // 16)
        start = sorted(r.randrange(length) for _ in range(n))
        end = [min(length - 1, x + r.randrange(longest)) for x in start]
        columns = ["{ %s, default id %s }" % (self.head(1, "loc.id"), seg), self.column(self.head(3, "loc.int.from"), "i", self.ints(start))]
        if self.p(.8):
            columns.append(self.column(self.head(4, "loc.int.to"), "i", self.ints(end)))
        if self.p(.6):
            columns.append(self.column(self.head(5, "loc.strand"), "i"))
        columns += [self.more() for _ in range(r.choice([0, 1, 2, 3]))]
        columns.append('{ header { field-name "Seq-table location" }, default loc int { from %d, to %d, id %s } }' % ((0, length - 1, seg) if self.p(.8) else (start[0], end[-1], seg)))
        columns.append('{ header { field-name "Sorted, max length" }, default int %d }' % (longest if self.p(.9) else r.randint(0, 9)))
        r.shuffle(columns)
        return "{ data seq-table { feat-type %d, num-rows %d, columns { %s } } }" % (self.pick([3, 5, 8, 8, 8, 9]), n, ", ".join(columns))

    def reference(self, segs):
        """the annotations of a region are those of another one"""
        r = self.r
        (seg, n), (other, m) = self.pick(segs), self.pick(segs)
        length = r.randint(1, min(n, m))
        a, b = r.randint(0, n - length), r.randint(0, m - length)
        strand = self.pick(["", ", strand minus", ", strand plus"])
        user = lambda what, data: 'user { type str "Seq-annot.data.%s", data { %s } }' % (what, data)
        desc = ["region int { from %d, to %d, id %s }" % (a, a + length - 1, seg)] if self.p(.95) else []
        for _ in range(r.choice([1, 1, 1, 2])):
            types = [self.pick(["{ label id %d, data int %d }" % (t, s) for t, s in ((1, 1), (3, 255), (5, 255), (8, 255), (5, 11), (9, 83))] + ["{ label id 1, data ints { 1, 3, 255 } }"]) for _ in range(r.randint(1, 3))]
            desc.append(user(self.pick(["ftable"] * 8 + ["align", "graph"]), "" if self.p(.5) else ", ".join(types)))
        loc = "int { from %d, to %d%s, id %s }" % (b, b + length - 1, strand, other) if self.p(.95) else "whole " + other
        return "{ desc { %s }, data locs { %s } }" % (", ".join(desc), ", ".join([loc] * (1 if self.p(.95) else 2)))

    def feature(self):
        """a feature of any kind but publications, for its label"""
        s, n = self.string, lambda k: str(self.r.randint(0, k))
        opt = lambda *x: "{ %s }" % ", ".join(f() for f in x if self.p(.5))
        amino = lambda: "aa %s %d" % (("iupacaa", self.r.randint(60, 95)) if self.p(.4) else ("ncbieaa", self.r.randint(40, 95)) if self.p(.5) else (self.pick(["ncbi8aa", "ncbistdaa"]), self.r.randint(-1, 30)))
        rna = lambda: self.pick([lambda: "", lambda: ", ext name " + self.pick([s(), '"ncRNA"', '"tmRNA"', '"misc_RNA"', '"mRNA x"']), lambda: ", ext tRNA { %s }" % (amino() if self.p(.8) else ""),
                                 lambda: ", ext gen " + opt(lambda: "class " + s(), lambda: "product " + s())])()
        kinds = [lambda: 'org { taxname %s }' % s(), lambda: "rna { type %s%s }" % (self.pick(["unknown", "premsg", "mRNA", "tRNA", "rRNA", "snRNA", "scRNA", "snoRNA", "ncRNA", "tmRNA", "miscRNA", "other"]), rna()),
                 lambda: "seq " + self.loc(), lambda: 'region ' + self.pick([s(), '"Domain"', '"x Domains"']), lambda: "comment NULL", lambda: "bond " + self.pick(["disulfide", "xlink", "other"]),
                 lambda: "site " + self.pick(["active", "metal-binding", "oxidative-deamination", "nitrosylation", "other"]), lambda: self.pick(["rsite str %s", "rsite db { db %s, tag id 7 }", "rsite db { db %s, tag str \"t\" }"]) % s(),
                 lambda: "user { %stype %s, data { } }" % ("class %s, " % s() if self.p(.4) else "", self.pick(["id 4", "str " + s()])), lambda: "txinit { name %s, txsystem unknown }" % s(),
                 lambda: "num cont { refnum 1, has-zero FALSE, ascending TRUE }", lambda: "psec-str " + self.pick(["helix", "sheet", "turn"]), lambda: "non-std-residue " + s(), lambda: "het " + s(),
                 lambda: "variation { %sname %s, data unknown NULL }" % (self.pick(["", 'id { db "dbSNP", tag id 12 }, ', 'id { db "dbSNP", tag str "ss5" }, ', 'id { db "x", tag id 1 }, ']), s()),
                 lambda: "clone { name %s }" % s()]
        qual = lambda: "qual { %s }" % ", ".join("{ qual %s, val %s }" % (self.pick(['"product"', '"note"', s()]), s()) for _ in range(self.r.randint(1, 3)))
        parts = ["data " + self.pick(kinds + [kinds[1]] * 5)()] + (["comment " + s()] if self.p(.4) else []) + ["location " + self.loc()] + ([qual()] if self.p(.4) else [])
        return "{ %s }" % ", ".join(parts)

    def any(self, segs):
        self.segs = segs
        return "{ data ftable { %s } }" % ", ".join(self.feature() for _ in range(self.r.randint(1, 12)))

    def variation(self, id, length):
        """one that fits in a table, or nearly so"""
        r, odd = self.r, self.r.random() < .15
        a = r.randrange(length)
        strand = self.pick(["", ", strand plus", ", strand minus"] + [", strand both"] * odd)
        if self.p(.6):
            loc = "pnt { point %d%s, id %s%s }" % (a, strand, id, self.pick(["", "", ", fuzz lim tr"] + [", fuzz lim tl"] * odd))
        else:
            loc = "int { from %d, to %d%s, id %s%s }" % (a, min(length - 1, a + r.randint(0, 300)), strand, id, ", fuzz-from lim lt" * (odd and self.p(.2)))
        value = lambda: self.pick(['"A"', '"C"', '"GT"', '"-"', '""', '"ACGTAC"', '"(LARGEDELETION)"'] + ['"%s"' % ("ACGT" * 9)] * odd)
        name = self.pick(["replace", "replace", "allele"])
        qual = ['{ qual "%s", val %s }' % (self.pick(["replace", "allele", "x"]) if odd and self.p(.2) else name, value()) for _ in range(r.choice([0, 1, 2, 2, 3, 4] + [5] * odd))]
        weight = lambda: str(self.pick([1, 2, 3, 10, 63] + [64, -1] * odd))
        if len(qual) < 4 and self.p(.2):
            qual.insert(r.randint(0, len(qual)), '{ qual "weight", val "%s" }' % weight())
            ext = ""
        else:
            field = lambda name, data: '{ label str "%s", data %s }' % (name, data)
            codes = self.pick(['str "%s"' % self.pick(["q1", "q2"]), "os '%s'H" % self.pick(["0102", "0A0B"] + ["01"] * odd)])
            ext = self.pick(["", "", ', ext { type str "dbSnpSynonymyData", data { %s } }' % field("weight", "int " + weight()),
                             ', ext { type str "dbSnpQAdata", data { %s } }' % ", ".join(self.pick([[field("Extra", 'str "e%d"' % r.randint(1, 3))], [field("QualityCodes", codes)],
                                                                                                     [field("QualityCodes", codes), field("Extra", 'str "e1"')]]))])
        dbxref = '{ db "dbSNP", tag %s }' % self.pick(["id %d" % r.randint(1, 10**6), 'str "%d"' % r.randint(1, 10**6)] + ['str "x"'] * odd)
        more = self.pick(["partial TRUE, ", "except FALSE, "]) if odd and self.p(.2) else ""
        comment = 'comment "c%d", ' % r.randint(1, 4) if self.p(.3) else ""
        return '{ data imp { key "%s" }, %s%slocation %s, qual { %s }%s, dbxref { %s } }' % (self.pick(["variation"] * 9 + ["misc_feature"]) if odd else "variation", more, comment, loc, ", ".join(qual), ext, dbxref)

    def variations(self, segs):
        self.segs = segs
        id, length = self.pick(segs)
        other = self.pick(segs) if self.p(.1) else (id, length)
        name = 'desc { name "SNP" }, ' if self.p(.7) else ""
        feats = [self.variation(*(other if self.p(.2) else (id, length))) for _ in range(self.r.randint(1, 20))] + [self.feature() for _ in range(self.pick([0, 0, 1, 3]))]
        self.r.shuffle(feats)
        return "{ %sdata ftable { %s } }" % (name, ", ".join(feats))

    def annot(self, segs, products):
        if self.p(float(os.environ.get("SNP", 0))):
            return self.variations(segs)
        kind = self.r.random()
        if self.p(.15):
            return self.any(segs)
        return self.table(segs, products) if kind < .6 else self.sorted(segs) if kind < .8 else self.reference(segs)
