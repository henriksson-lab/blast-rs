"""Makes WGS projects for the comparisons: VDB databases with invented sequences, scaffolds, proteins and features.

usage: wgs.py <make_vdb, built from make_vdb.c> <interfaces/ of ncbi-vdb> <directory for the projects> [names of the projects]
The variable DATATOOL is a directory with NCBI's program datatool.

The schema is that of ncbi-vdb with the columns that newer projects have besides, whose names and sizes are those that NCBI's reader asks
for. Columns that a project doesn't have are left out.
"""
import os, random, shutil, struct, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + "/../remote")
import asn, id2

COMP = str.maketrans("ACGTN", "TGCAN")
AA = "ARNDCQEGHILKMFPSTWYV"
SIZES = {"a": 8, "B": 8, "b": 8, "?": 8, "h": 16, "H": 16, "i": 32, "I": 32, "q": 64, "Q": 64}
N4 = {c: i for i, c in enumerate("-ACMGRSVTWYHKDBN")}

NUC = """
    extern column < U8 > zip_encoding MOL;
    extern column < ascii > zip_encoding SEQID_GNL_PREFIX;
    extern column < ascii > zip_encoding PUBLIC_COMMENT;
    extern column < NCBI:asn:binary > zip_encoding NUC_PROT_DESCR;
    extern column < bool > zip_encoding CIRCULAR;
    extern column < I32 > izip_encoding HASH;
    extern column < I64 > izip_encoding FEAT_ROW_START;
    extern column < I64 > izip_encoding FEAT_ROW_END;
    extern column < I64 > izip_encoding FEAT_PRODUCT_ROW_ID;
    extern column < U8 > zip_encoding AMBIGUITY_MASK;
    extern column < INSDC:coord:zero > izip_encoding AMBIGUITY_POS;
    extern column < INSDC:4na:bin > zip_encoding AMBIGUITY_4NA;
    extern column < INSDC:coord:zero > izip_encoding CLIP_START;
    extern column < INSDC:coord:len > izip_encoding CLIP_LEN;
"""
PROT = """
    extern column < ascii > zip_encoding GB_ACCESSION;
    extern column < U32 > izip_encoding ACC_VERSION;
    extern column < ascii > zip_encoding SEQID_GNL_PREFIX;
    extern column utf8 PROTEIN_NAME = idx:text:project #1.0 < 'protein_name' > ( .PROTEIN_NAME );
    physical column < utf8 > zip_encoding .PROTEIN_NAME = idx:text:insert #1.0 < 'protein_name' > ( PROTEIN_NAME );
    extern column < ascii > zip_encoding PRODUCT_NAME;
    extern column < ascii > zip_encoding PUBLIC_COMMENT;
    extern column < ascii > zip_encoding REF_ACC;
    extern column < INSDC:coord:len > izip_encoding PROTEIN_LEN;
    extern column < NCBI:taxid > izip_encoding TAXID;
    extern column < I32 > izip_encoding HASH;
    extern column < I64 > izip_encoding FEAT_ROW_START;
    extern column < I64 > izip_encoding FEAT_ROW_END;
    extern column < I64 > izip_encoding FEAT_PRODUCT_ROW_ID;
    extern column < I64 > izip_encoding REPLACED_BY;
    extern column < I64 > izip_encoding REPLACES;
"""
SCAF = """
    extern column < bool > zip_encoding CIRCULAR;
    extern column < I64 > izip_encoding FEAT_ROW_START;
    extern column < I64 > izip_encoding FEAT_ROW_END;
    extern column < NCBI:gb_state > izip_encoding GB_STATE;
"""
TABLES = """
table NCBI:WGS:tbl:feature #1
{
    extern column < U8 > zip_encoding FEAT_TYPE;
    extern column < U8 > zip_encoding LOC_SEQ_TYPE;
    extern column < ascii > zip_encoding LOC_ACCESSION;
    extern column < I64 > izip_encoding LOC_ROW_ID;
    extern column < INSDC:coord:zero > izip_encoding LOC_START;
    extern column < INSDC:coord:len > izip_encoding LOC_LEN;
    extern column < U8 > zip_encoding LOC_STRAND;
    extern column < U8 > zip_encoding PRODUCT_SEQ_TYPE;
    extern column < ascii > zip_encoding PRODUCT_ACCESSION;
    extern column < I64 > izip_encoding PRODUCT_ROW_ID;
    extern column < INSDC:coord:zero > izip_encoding PRODUCT_START;
    extern column < INSDC:coord:len > izip_encoding PRODUCT_LEN;
    extern column < NCBI:asn:binary > zip_encoding SEQ_FEAT;
};
table NCBI:WGS:tbl:prot_acc_idx #1
{
    extern column utf8 ACCESSION = idx:text:project #1.0 < 'accession' > ( .ACCESSION );
    physical column < utf8 > zip_encoding .ACCESSION = idx:text:insert #1.0 < 'accession' > ( ACCESSION );
    extern column < I64 > izip_encoding %s;
    readonly column vdb:row_id_range %s_ROW_RANGE = idx:text:lookup #1.0 < 'accession', '%s_QUERY' > ();
};
"""
INDEX = """version 1;
include 'vdb/vdb.vschema';
table NCBI:WGS:tbl:index_gi #1
{
    extern column < ascii > zip_encoding WGS_PREFIX;
};
table NCBI:WGS:tbl:index_acc #1
{
    extern column utf8 ACCESSION = idx:text:project #1.0 < '%s' > ( .ACCESSION );
    physical column < utf8 > zip_encoding .ACCESSION = idx:text:insert #1.0 < '%s' > ( ACCESSION );
    extern column < U16 > izip_encoding ACCESSION_RANGE;
    extern column < ascii > zip_encoding WGS_PREFIX;
};
database NCBI:WGS:db:index #1
{
    table NCBI:WGS:tbl:index_gi #1 GI_IDX;
    table NCBI:WGS:tbl:index_acc #1 ACC_IDX;
};
"""


def contig_schema(kind):
    """the schema of a project; its index of proteins has the names of one of the two kinds"""
    with open(f"{INTERFACES}/ncbi/wgs-contig.vschema") as f:
        s = f.read()

    def add(before, text):
        nonlocal s
        assert s.count(before) == 1, before
        s = s.replace(before, text + before)
    add("    ascii out_seqid_gi = ", NUC)
    s = s.replace("    INSDC:coord:len  trim_len = (", "    INSDC:coord:len  trim_len = .CLIP_LEN | (")
    s = s.replace("    INSDC:coord:zero trim_start = <", "    INSDC:coord:zero trim_start = .CLIP_START | <")
    add("    /* outputs to spotname */\n    ascii out_seqid_name = sprintf < \"TBD\" >", PROT)
    add("    /* COMPONENT_LINKAGE\n", SCAF)
    add("/*--------------------------------------------------------------------------\n * contig\n */", TABLES % (("ROW_ID", "NAME", "NAME") if kind == "new" else ("PROTEIN_ROW_ID", "ACCESSION", "ACCESSION")))
    add("    table NCBI:WGS:view:scaffold #1 SCAFFOLD;", "    table NCBI:WGS:tbl:feature #1 FEATURE;\n    table NCBI:WGS:tbl:prot_acc_idx #1 PROT_ACC_IDX;\n")
    return s


class Table:
    """rows of a table: values by column; a column is there if any row has it"""
    def __init__(self, name, types):
        self.name, self.types, self.rows = name, types, []

    def add(self, row_id=None, **values):
        self.rows.append((row_id or len(self.rows) + 1, values))
        return self.rows[-1][0]

    def lines(self):
        columns = [c for c in self.types if any(c in v for _, v in self.rows)]
        yield f"T\t{self.name}"
        for c in columns:
            as_, t = self.types[c]
            yield f"C\t{f'({as_})' if as_ else ''}{c}\t{SIZES[t]}"
        yield "O"
        for row_id, values in self.rows:
            yield f"R\t{row_id}"
            for i, c in enumerate(columns):
                t, v = self.types[c][1], values.get(c, [False] if self.types[c][1] == "?" else [])
                if t == "a":
                    b = v if isinstance(v, bytes) else (v or "").encode()
                    n = len(b)
                else:
                    v = v if isinstance(v, (list, tuple)) else [v]
                    n, b = len(v), struct.pack(f"<{len(v)}{t}", *v)
                yield f"V\t{i}\t{n}\t{b.hex()}"
        yield "E"


SEQUENCE = {"ACCESSION": ("ascii", "a"), "ACC_VERSION": ("U32", "I"), "CONTIG_NAME": ("utf8", "a"), "TITLE": ("ascii", "a"), "READ": ("INSDC:dna:text", "a"), "QUALITY": ("INSDC:quality:phred", "B"),
            "GI": ("NCBI:gi", "Q"), "TAXID": ("NCBI:taxid", "I"), "GB_STATE": ("NCBI:gb_state", "I"), "DESCR": ("", "a"), "ANNOT": ("", "a"), "GAP_START": ("INSDC:coord:zero", "i"), "GAP_LEN": ("INSDC:coord:len", "I"),
            "GAP_PROPS": ("", "h"), "GAP_LINKAGE": ("", "i"), "MOL": ("", "B"), "SEQID_GNL_PREFIX": ("", "a"), "PUBLIC_COMMENT": ("", "a"), "NUC_PROT_DESCR": ("", "a"), "CIRCULAR": ("", "?"), "HASH": ("", "i"),
            "FEAT_ROW_START": ("", "q"), "FEAT_ROW_END": ("", "q"), "AMBIGUITY_MASK": ("", "B"), "AMBIGUITY_POS": ("", "i"), "AMBIGUITY_4NA": ("", "B"), "CLIP_START": ("", "i"), "CLIP_LEN": ("", "I")}
PROTEIN = {"PROTEIN": ("INSDC:protein:text", "a"), "ACCESSION": ("ascii", "a"), "GB_ACCESSION": ("", "a"), "ACC_VERSION": ("", "I"), "SEQID_GNL_PREFIX": ("", "a"), "PROTEIN_NAME": ("utf8", "a"), "PRODUCT_NAME": ("", "a"), "TITLE": ("", "a"),
           "PUBLIC_COMMENT": ("", "a"), "REF_ACC": ("", "a"), "PROTEIN_LEN": ("", "I"), "TAXID": ("", "I"), "HASH": ("", "i"), "GI": ("", "Q"), "GB_STATE": ("", "I"), "DESCR": ("", "a"), "ANNOT": ("", "a"),
           "FEAT_ROW_START": ("", "q"), "FEAT_ROW_END": ("", "q"), "FEAT_PRODUCT_ROW_ID": ("", "q"), "REPLACED_BY": ("", "q"), "REPLACES": ("", "q")}
SCAFFOLD = {"SCAFFOLD_NAME": ("utf8", "a"), "COMPONENT_START": ("", "i"), "COMPONENT_LEN": ("", "I"), "COMPONENT_PROPS": ("", "h"), "COMPONENT_ID": ("", "q"), "COMPONENT_LINKAGE": ("", "i"), "CIRCULAR": ("", "?"),
            "FEAT_ROW_START": ("", "q"), "FEAT_ROW_END": ("", "q"), "GB_STATE": ("", "I")}
FEATURE = {"FEAT_TYPE": ("", "B"), "LOC_SEQ_TYPE": ("", "B"), "LOC_ACCESSION": ("", "a"), "LOC_ROW_ID": ("", "q"), "LOC_START": ("", "i"), "LOC_LEN": ("", "I"), "LOC_STRAND": ("", "B"), "PRODUCT_SEQ_TYPE": ("", "B"),
           "PRODUCT_ACCESSION": ("", "a"), "PRODUCT_ROW_ID": ("", "q"), "PRODUCT_START": ("", "i"), "PRODUCT_LEN": ("", "I"), "SEQ_FEAT": ("", "a")}
GI_IDX = {"NUC_ROW_ID": ("", "q"), "PROT_ROW_ID": ("", "q")}


def write_vdb(name, schema, type_, tables, meta=()):
    if ONLY and name not in ONLY:
        return
    shutil.rmtree(f"{OUT}/{name}", ignore_errors=True)
    path = f"{OUT}/{name}.vschema"
    with open(path, "w") as f:
        f.write(schema)
    lines = [x for t in tables if t.rows for x in t.lines()] + [f"M\t{t}\t{node}\t{b.hex()}" for t, node, b in meta]
    r = subprocess.run([MAKE_VDB, INTERFACES, path, type_, f"{OUT}/{name}"], input="\n".join(lines).encode() + b"\n", capture_output=True)
    os.remove(path)
    if r.returncode:
        raise Exception(f"{name}: {r.stderr.decode()}")
    print("made", name, flush=True)


def items(text, module, at):
    """the binary values in a list, found by the numbers `at`"""
    d = asn.binary(text, module)
    node = id2.parse(d)
    for i in at:
        node = node[1][i]
    return [d[start:end] for _, _, start, end in node[1]]


def descrs(texts):
    return items(f"Seq-descr ::= {{ {', '.join(texts)} }}", "seq/seq.asn", []) if texts else []


def feats(texts):
    return items(f"Seq-annot ::= {{ data ftable {{ {', '.join(texts)} }} }}", "seq/seq.asn", [0, 0, 0]) if texts else []


def annot(texts):
    return asn.binary(f"Seq-annot ::= {{ data ftable {{ {', '.join(texts)} }} }}", "seq/seq.asn")


def letters(rnd, n, alphabet="ACGT"):
    return "".join(rnd.choices(alphabet, k=n))


def cds(protein):
    codon = {a: c for c, a in id2_codons().items() if a != "*"}
    return "".join(codon[a] for a in protein) + "TAA"


def id2_codons():
    return {a + b + c: "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"["ACGT".index(a) * 16 + "ACGT".index(b) * 4 + "ACGT".index(c)] for a in "ACGT" for b in "ACGT" for c in "ACGT"}


class Project:
    def __init__(self, prefix, digits, seed, gi=0, names="", organism=("Homo sapiens", 9606), feat_id="gi", kind="new"):
        self.prefix, self.digits, self.rnd, self.gi, self.names, self.organism, self.feat_id, self.kind = prefix, digits, random.Random(seed), gi, names, organism, feat_id, kind
        self.contigs, self.proteins, self.features, self.scaffolds = [], [], [], []
        self.meta = [("SEQUENCE", "ACC_PREFIX", prefix.encode())]
        self.next_gi = gi

    def acc(self, row, type_=""):
        return f"{self.prefix}{type_}{row:0{self.digits}}"

    def new_gi(self):
        self.next_gi += 1
        return self.next_gi - 1

    def loc(self, acc, version, gi, a, b, minus=False):
        id = f"gi {gi}" if self.feat_id == "gi" and gi else f'genbank {{ accession "{acc}"{f", version {version}" if self.feat_id != "nover" else ""} }}'
        return f"int {{ from {a}, to {b}, strand {'minus' if minus else 'plus'}, id {id} }}"

    def contig(self, n, gaps=(), amb=0, version=1, ns=(), quality=None, clip=None, genes=0, sites=0, protein_length=60, **columns):
        """a sequence with gaps [(start, length, props, linkage)] that the table names, `ns` [(start, length)] that it doesn't, and other ambiguous letters"""
        rnd, row = self.rnd, len(self.contigs) + 1
        s = list(letters(rnd, n))
        gi = columns.pop("GI", None)
        if gi is None and self.gi:
            gi = self.new_gi()
        if gi:
            columns["GI"] = gi
        inside = [False] * n
        for start, length, *_ in list(gaps) + list(ns):
            for i in range(start, start + length):
                s[i], inside[i] = "N", True
        # genes, with proteins
        first = len(self.features) + 1
        offset = clip[-1][0] if clip else 0
        taken = 50
        for g in range(genes):
            p = "M" + letters(rnd, protein_length - 1 - g % 7, AA)
            gene = cds(p)
            while any(inside[taken:taken + len(gene)]):
                taken += 13
            if taken + len(gene) > n - 10:
                break
            minus = g % 3 == 1
            s[taken:taken + len(gene)] = gene if not minus else gene[::-1].translate(COMP)
            a, b = taken - offset, taken - offset + len(gene) - 1
            loc = self.loc(self.acc(row), version, gi, a, b, minus)
            tag = f"{self.prefix}_{row}_{g + 1}"
            self.features.append((3 if g % 5 == 4 else 1, 0, row, a, len(gene), minus, None, f'{{ data gene {{ locus "g{g + 1}", locus-tag "{tag}" }}, location {loc} }}'))
            prot = self.protein(p, tag, f"protein {g + 1} of {row}", version=1 + g % 2, cds_row=len(self.features) + 1)
            product = f"gi {prot['gi']}" if prot["gi"] and self.feat_id == "gi" else f'genbank {{ accession "{prot["acc"]}", version {prot["version"]} }}'
            self.features.append((3, 0, row, a, len(gene), minus, prot, f'{{ data cdregion {{ frame one, code {{ id {self.rnd.choice([1, 11])} }} }}, product whole {product}, location {loc}, qual {{ {{ qual "note", val "a note" }} }}, xref {{ {{ data gene {{ locus-tag "{tag}" }} }} }} }}'))
            taken += len(gene) + rnd.randrange(3, 40)
        for i in range(sites):
            a = rnd.randrange(n - 20 - offset)
            loc = self.loc(self.acc(row), version, gi, a, a + 9)
            self.features.append((8, 0, row, a, 10, False, None, f'{{ data imp {{ key "misc_feature", loc "x" }}, comment "site {i}", location {loc}, dbxref {{ {{ db "taxon", tag id {i} }}, {{ db "X", tag str "s{i}" }} }} }}'))
        amb_pos = sorted(i for i in rnd.sample(range(n), min(amb, n)) if not inside[i])
        for i in amb_pos:
            s[i] = rnd.choice("RYKMSWBDHVN")
        if len(self.features) >= first:
            columns.update(FEAT_ROW_START=first, FEAT_ROW_END=len(self.features))
        if gaps:
            columns.update(GAP_START=[g[0] for g in gaps], GAP_LEN=[g[1] for g in gaps], GAP_PROPS=[g[2] for g in gaps])
            if len(gaps[0]) > 3:
                columns["GAP_LINKAGE"] = [g[3] for g in gaps]
        if quality is not None:
            columns["QUALITY"] = [0 if c == "N" else rnd.randrange(quality[0], quality[1] + 1) for c in s] if quality else []
        if clip:
            columns.update(CLIP_START=[c[0] for c in clip], CLIP_LEN=[c[1] for c in clip])
        s = "".join(s)
        explicit = [i for i, c in enumerate(s) if c not in "ACGT" and not (gaps and any(g[0] <= i < g[0] + g[1] for g in gaps))] if self.names != "old" else []
        self.contigs.append(dict(columns, ACCESSION=self.acc(row), ACC_VERSION=version, READ=s, row_amb=explicit))
        return row

    def protein(self, p, name, title, version=1, cds_row=None, **columns):
        row = len(self.proteins) + 1
        gi = self.new_gi() if self.gi else 0
        acc = f"{self.protein_letters()}{row:05}" if self.protein_letters() else self.acc(row, "P")
        columns = dict(columns, PROTEIN=p, PROTEIN_LEN=len(p), PROTEIN_NAME=name, TITLE=title, PRODUCT_NAME=title.upper(), ACC_VERSION=version, GB_STATE=columns.get("GB_STATE", 0))
        if gi:
            columns["GI"] = gi
        if self.protein_letters():
            columns["GB_ACCESSION"] = acc
        if cds_row:
            columns["FEAT_PRODUCT_ROW_ID"] = cds_row
        self.proteins.append(columns)
        return dict(gi=gi, acc=acc, version=version, row=row, length=len(p))

    def protein_letters(self):
        return {"ABCD01": "EAA", "AAAA02": "EAB", "ABCDEF01": "KAA", "ABCDEG01": "KAB"}.get(self.prefix)

    def scaffold(self, parts, name, linkage=True, **columns):
        """parts: (row, start from 1, length, props) or (length, props, linkage)"""
        gaps = [p for p in parts if len(p) == 3]
        rows = [p for p in parts if len(p) == 4]
        c = dict(columns, SCAFFOLD_NAME=name, COMPONENT_START=[p[1] if len(p) == 4 else 0 for p in parts], COMPONENT_LEN=[p[2] if len(p) == 4 else p[0] for p in parts],
                 COMPONENT_PROPS=[p[3] if len(p) == 4 else p[1] for p in parts], COMPONENT_ID=[p[0] for p in rows])
        if linkage:
            c["COMPONENT_LINKAGE"] = [p[2] for p in gaps]
        self.scaffolds.append(c)

    def number_meta(self, node, n, table="SEQUENCE", size=8):
        self.meta.append((table, node, n.to_bytes(size, "little")))

    def master(self, descr):
        id = f'genbank {{ accession "{self.prefix[:-2]}{"0" * (self.digits + 2)}", version {int(self.prefix[-2:])} }}'
        self.meta.append(("SEQUENCE", "MASTER", asn.binary(f"Seq-entry ::= seq {{ id {{ {id} }}, descr {{ {', '.join(descr)} }}, inst {{ repr virtual, mol dna }} }}", "seqset/seqset.asn")))

    def write(self, masks=True, title=True, descr=True, set_descr=False):
        name, taxid = self.organism
        seq, prot, scaf, feat, gi_idx, prot_idx = Table("SEQUENCE", SEQUENCE), Table("PROTEIN", PROTEIN), Table("SCAFFOLD", SCAFFOLD), Table("FEATURE", FEATURE), Table("GI_IDX", GI_IDX), Table("PROT_ACC_IDX", {"ACCESSION": ("utf8", "a"), "ROW_ID": ("", "q"), "PROTEIN_ROW_ID": ("", "q")})
        nuc_gi, prot_gi = {}, {}
        texts = [[f'title "{name} contig{i + 1}, whole genome shotgun sequence"', id2.source(name, taxid), "molinfo { biomol genomic, tech wgs }"] for i in range(len(self.contigs))]
        flat = descrs([t for x in texts for t in x]) if descr else []
        for i, c in enumerate(self.contigs):
            c = dict(c)
            amb = c.pop("row_amb")
            c.setdefault("CONTIG_NAME", f"{self.names or 'contig'}{i + 1}")
            c["TITLE"] = f"{name} contig {i + 1}" if title else ""
            if descr and "DESCR" not in c:
                parts = b"".join(flat[3 * i:3 * i + 3])
                c["DESCR"] = b"\x31\x80" + parts + b"\0\0" if i % 2 and set_descr else parts
            if masks:
                blocks = {p // 1024 for p in amb}
                mask = [0] * (max(blocks) // 8 + 1) if blocks else []
                for b in blocks:
                    mask[b // 8] |= 1 << b % 8
                c["AMBIGUITY_MASK"] = mask
                if masks == "all":
                    c.update(AMBIGUITY_POS=amb, AMBIGUITY_4NA=[N4[c["READ"][p]] for p in amb])
            if c.get("GI"):
                nuc_gi[c["GI"]] = i + 1
            seq.add(**c)
        for i, p in enumerate(self.proteins):
            if p.get("GI"):
                prot_gi[p["GI"]] = i + 1
            prot.add(**p)
        for c in self.scaffolds:
            scaf.add(**c)
        for f, b in zip(self.features, feats([f[-1] for f in self.features])):
            type_, seq_type, row, a, length, minus, product, _ = f
            v = dict(FEAT_TYPE=type_, LOC_SEQ_TYPE=seq_type, LOC_ACCESSION=self.acc(row, ["", "S", "P"][seq_type]), LOC_ROW_ID=row, LOC_START=a, LOC_LEN=length, LOC_STRAND=2 if minus else 1, SEQ_FEAT=b)
            if product:
                v.update(PRODUCT_SEQ_TYPE=2, PRODUCT_ACCESSION=product["acc"], PRODUCT_ROW_ID=product["row"], PRODUCT_START=0, PRODUCT_LEN=product["length"])
            feat.add(**v)
        gis = {**nuc_gi, **prot_gi}
        for gi in range(min(gis), max(gis) + 1) if gis else []:
            v = {}
            if gi in nuc_gi:
                v["NUC_ROW_ID"] = nuc_gi[gi]
            if gi in prot_gi:
                v["PROT_ROW_ID"] = prot_gi[gi]
            gi_idx.add(gi, **v)
        accs = {}
        for i, p in enumerate(self.proteins):
            if p.get("GB_ACCESSION"):
                accs.setdefault(p["GB_ACCESSION"], []).append(i + 1)
        for acc, rows in sorted(accs.items()):
            prot_idx.add(ACCESSION=acc, **{"ROW_ID" if self.kind == "new" else "PROTEIN_ROW_ID": rows})
        meta = self.meta
        write_vdb(self.prefix, contig_schema(self.kind), "NCBI:WGS:db:contig", [seq, prot, scaf, feat, gi_idx, prot_idx], meta)


def user(kind, fields=()):
    return f'user {{ type str "{kind}", data {{ {", ".join(f"""{{ label str "{k}", data str "{v}" }}""" for k, v in fields)} }} }}'


MASTER = ['title "the whole project"', 'comment "a comment of the project"', 'pub { pub { sub { authors { names std { { name name { last "Someone" } } } }, date std { year 2020 } } } }', "create-date std { year 2020, month 1, day 2 }",
          "molinfo { biomol genomic, tech wgs }", user("DBLink", [("BioProject", "PRJNA1")]), user("StructuredComment", [("StructuredCommentPrefix", "##Genome-Assembly-Data-START##"), ("Assembly Method", "x")]), user("Other", [("a", "b")])]


def abcd01():
    """columns of new projects: gaps with evidence, ambiguities, qualities, names, scaffolds, proteins, features and gis"""
    p = Project("ABCD01", 6, 1, gi=700100)
    p.contig(3000, genes=5, quality=(10, 40))
    p.contig(9000, gaps=[(1000, 100, -6, 1 | 2), (4000, 57, -5, 1 | 4 | 16), (7000, 1, -9, 0)], amb=20, genes=8, sites=3, quality=(1, 60))
    p.contig(500, amb=3, quality=(0, 0))
    p.contig(20000, gaps=[(3000 + 1500 * i, 30 + i, -(4 * k + 1 + i % 2), 1 << i % 12) for i, k in enumerate(range(9))], amb=5, genes=30, quality=(5, 50))
    p.contig(1024, GB_STATE=1)
    p.contig(2048, GB_STATE=2, amb=10)
    p.contig(2100, GB_STATE=3)
    p.contig(2200, GB_STATE=4, CIRCULAR=True, PUBLIC_COMMENT="a public comment", HASH=12345)
    p.contig(2300, GB_STATE=6)
    p.contig(5000, ns=[(0, 100), (1000, 30), (4900, 100)], amb=30)
    p.protein("M" + letters(p.rnd, 80, AA), "alone", "a protein without a gene")
    p.protein("M" + letters(p.rnd, 90, AA), "replaced", "a replaced protein", GB_STATE=2, REPLACED_BY=len(p.proteins) + 2)
    p.protein("M" + letters(p.rnd, 90, AA), "newer", "a newer protein", version=2, REPLACES=len(p.proteins), PUBLIC_COMMENT="another", REF_ACC="WP_000000001.1", HASH=99, TAXID=9606)
    for c in p.contigs:
        c.setdefault("GB_STATE", 0)
    p.scaffold([(1, 1, 3000, 16), (100, -6, 3), (2, 1, 9000, 32), (57, -5, 5), (4, 101, 5000, 16)], "scaffold1")
    p.scaffold([(3, 1, 500, 0), (20, -1, 0), (10, 11, 4000, 16 + 3)], "scaffold2", CIRCULAR=True)
    p.scaffold([(1, 1, 100, 16)], "3")
    p.number_meta("TAXID", 9606, size=4)
    p.master(MASTER)
    p.write(masks="all", set_descr=True)


def abce01():
    """columns of old projects: gaps have to be found in the sequence"""
    p = Project("ABCE01", 6, 2, names="old", organism=("Mus musculus", 10090))
    for i in range(12):
        p.contig(400 + 700 * i, ns=[(200, 10 + 5 * i)] if i % 3 else [], amb=i * 2, quality=[(), (3, 30)][i % 2] if i else (2, 9))
    p.contig(200000, ns=[(20000, 100), (50000, 20), (50030, 19), (150000, 5000)], amb=100)
    p.contig(3000, ns=[(0, 3000)])
    p.scaffold([(1, 1, 400, 16), (100, -2, 0), (2, 1, 1100, 32)], "scaf1", linkage=False)
    p.write(masks=False)


def gabc01():
    """a transcriptome"""
    p = Project("GABC01", 8, 3, organism=("Escherichia coli", 562))
    for i in range(20):
        p.contig(200 + 100 * i, amb=i % 4, CONTIG_NAME=str(100 + i) if i % 2 else f"0{i}", TAXID=562 + i % 2)
    p.number_meta("EXTRA_TAXIDS", 1)
    p.number_meta("TAXID", 562, size=4)
    p.write(masks=True, descr=False)


def abcdef01(prefix="ABCDEF01", versions=False):
    """clipping, prefixes of names, and features with accessions; with `versions` also several versions of a sequence, which BLAST itself can't read"""
    p = Project(prefix, 7, 4, organism=("Homo sapiens", 9606), feat_id="acc", kind="backup")
    for i in range(8):
        n = 1500 + 800 * i
        clip = [(0, n)] if i % 4 == 0 else [(10, n - 100), (25, n - 40)] if i % 4 == 1 else [(0, n), (0, n - 7), (3, n - 3)] if i % 4 == 2 else [(30, n - 60)]
        if not versions:
            clip = clip[-1:]
        p.contig(n, clip=clip, version=[1, 2, 5, 1][i % 4], genes=2, amb=i, SEQID_GNL_PREFIX="LAB:x" if i != 5 else "LAB:y", MOL=1, NUC_PROT_DESCR=b"".join(descrs([f'comment "of the set {i}"', user("StructuredComment", [("StructuredCommentPrefix", "p")])])) if i % 2 else b"")
    for x in p.proteins:
        x["SEQID_GNL_PREFIX"] = "LAB:x"
    p.master(MASTER)
    p.number_meta("SEQ_ID_TYPE", 5)
    p.write(masks=True)


def abcdeh01():
    """clipped sequences in pieces; the second is one that NCBI's reader can't split, see wgsread.rs"""
    for prefix, n in (("ABCDEH01", 150000), ("ABCDEI01", 300000)):
        p = Project(prefix, 7, 8, organism=("Homo sapiens", 9606))
        p.contig(n, gaps=[(1000, 100, -5, 1), (140000, 300, -6, 1)], clip=[(25, n - 100)], amb=30)
        p.write(masks=True)


def aaaa02():
    """big sequences, in pieces"""
    p = Project("AAAA02", 6, 5, gi=900000, organism=("Mus musculus", 10090))
    p.contig(700000, gaps=[(100000, 1000, -5, 3), (262100, 100, -6, 1), (400000, 200000, -9, 0)], amb=300, genes=200, sites=200, quality=(3, 60))
    p.contig(131072, amb=2, genes=70, quality=(3, 60))
    p.contig(300000, gaps=[(262144, 500, -5, 1)], sites=100)
    p.contig(100000, genes=65)
    p.contig(50000, sites=64)
    p.scaffold([(1, 1, 700000, 16), (100, -6, 1), (2, 1, 131072, 32)], "chr1")
    p.write(masks=True)


def aaab01():
    """a project that was replaced, with descriptions only of the project, features without versions, and annotations of the old kind"""
    p = Project("AAAB01", 6, 6, organism=("Homo sapiens", 9606), feat_id="nover")
    for i in range(3):
        p.contig(2000 + i, amb=1, genes=40 if i == 1 else 2, protein_length=20 if i == 1 else 60, sites=70 if i == 1 else 0)
    p.number_meta("GB_STATE", 2)
    p.master(MASTER[1:])
    p.write(masks="all", descr=False)
    p = Project("AAAC01", 6, 7, gi=950000)
    p.contig(3000, ANNOT=annot(['{ data gene { locus "old" }, location int { from 1, to 100, id gi 950000 } }']))
    p.contig(3100, GB_STATE=1)
    p.protein("M" + letters(p.rnd, 80, AA), "x", "with annotation", DESCR=b"".join(descrs(['title "protein with a description"'])), ANNOT=annot(['{ data region "R", location int { from 1, to 10, id gi 950002 } }']))
    p.number_meta("GB_STATE", 1)
    p.write(masks=False)


def index(name, prefixed):
    """the index that tells the project of a gi or the accession of a protein"""
    gis, accs = Table("GI_IDX", {"WGS_PREFIX": ("", "a")}), Table("ACC_IDX", {"ACCESSION": ("utf8", "a"), "ACCESSION_RANGE": ("", "H"), "WGS_PREFIX": ("", "a")})
    for gi in range(700000, 700400):
        gis.add(gi, WGS_PREFIX="ABCD01" if gi >= 700100 else "")
    if prefixed:
        for a, r, w in (("EAA0", [0, 9999], "ABCD01"), ("EAB0", [0, 9999], "AAAA02"), ("KAA0", [0, 5], "ABCDEF01"), ("KAA0", [6, 99], "ABCDEF01")):
            accs.add(ACCESSION=a, ACCESSION_RANGE=r, WGS_PREFIX=w)
    else:
        for i in range(1, 40):
            accs.add(ACCESSION=f"EAA{i:05}", WGS_PREFIX="ABCD01")
    key = "accession_prefix" if prefixed else "accession"
    write_vdb(name, INDEX % (key, key), "NCBI:WGS:db:index", [gis, accs])


if __name__ == "__main__":
    MAKE_VDB, INTERFACES, OUT = map(os.path.abspath, sys.argv[1:4])
    ONLY = sys.argv[4:]
    asn.NCBI = os.environ["DATATOOL"]
    os.makedirs(OUT, exist_ok=True)
    with ThreadPoolExecutor(8) as pool:
        jobs = [pool.submit(f) for f in (abcd01, abce01, gabc01, abcdef01, aaaa02, aaab01, abcdeh01)] + [pool.submit(abcdef01, "ABCDEG01", True), pool.submit(index, "ZZZZ79", True), pool.submit(index, "ZZZZ99", False)]
        for j in jobs:
            if j.exception():
                print("FAILED", repr(j.exception())[:1500])
