"""The comparisons for WGS projects, whose files wgs.py makes: searches, sequences from the files, and archives with invented alignments to
all that a project has, for blast_formatter_vdb.

cases(directory of the projects, directory for the archives) gives (name, arguments, working directory, variables).
"""
import random

RND = random.Random(5)
QN, QP = "".join(RND.choices("ACGT", k=60)), "M" + "".join(RND.choices("ARNDCQEGHILKMFPSTWYV", k=29))
PROJECTS = ["AAAA02", "AAAB01", "AAAC01", "ABCD01", "ABCDEF01", "ABCDEG01", "ABCE01", "GABC01"]
TABLE = "6 qseqid sseqid sallseqid sacc saccver sgi sallgi stitle salltitles staxids slen sstart send qseq sseq sstrand"


def align(i, id, start, minus, prot):
    n = 30 if prot else 60
    strands = "" if prot else f", strands {{ plus, {'minus' if minus else 'plus'} }}"
    return (f'{{ type partial, dim 2, score {{ {{ id str "score", value int {200 - i} }}, {{ id str "blast_score", value int {200 - i} }}, {{ id str "e_value", value real {{ {i + 1}, 10, -20 }} }}, '
            f'{{ id str "bit_score", value real {{ {1000 - i}, 10, -1 }} }}, {{ id str "num_ident", value int {n} }} }}, segs denseg {{ dim 2, numseg 1, ids {{ local str "Query_1", {id} }}, starts {{ 0, {start} }}, lens {{ {n} }}{strands} }} }}')


def archive(path, db, hits, prot):
    """hits: (id, start[, minus])"""
    aligns = ", ".join(align(i, h[0], h[1], len(h) > 2 and h[2], prot) for i, h in enumerate(hits))
    query = f'repr raw, mol {"aa" if prot else "na"}, length {30 if prot else 60}, seq-data {f"iupacaa {chr(34)}{QP}" if prot else f"iupacna {chr(34)}{QN}"}"'
    ka = "{ lambda { 267, 10, -3 }, k { 41, 10, -3 }, h { 14, 10, -2 }, gapped TRUE }" if prot else "{ lambda { 128, 10, -2 }, k { 46, 10, -2 }, h { 85, 10, -2 }, gapped TRUE }"
    with open(path, "w") as f:
        f.write(f'''Blast4-archive ::= {{ request {{ ident "2.17.0+", body queue-search {{ program "{'blastp' if prot else 'blastn'}", service "{'plain' if prot else 'megablast'}",
queries bioseq-set {{ seq-set {{ seq {{ id {{ local str "Query_1" }}, descr {{ title "q1 a query" }}, inst {{ {query} }} }} }} }}, subject database "{db}",
algorithm-options {{ {{ name "EvalueThreshold", value cutoff e-value {{ 1, 10, 1 }} }}, {{ name "HitlistSize", value integer 500 }} }} }} }},
results {{ alignments {{ {aligns} }}, masks {{ }}, ka-blocks {{ {ka}, {ka} }}, search-stats {{ "Effective search space: 1000", "Effective search space used: 1000", "Length adjustment: 10" }} }} }}
''')


def gb(acc, version=1, kind="genbank"):
    return f'{kind} {{ accession "{acc}"{f", version {version}" if version else ""} }}'


def gnl(db, tag):
    return f'general {{ db "{db}", tag {f"id {tag}" if isinstance(tag, int) else f"str {chr(34)}{tag}{chr(34)}"} }}'


def hits():
    """by name: (projects, hits, whether they are proteins)"""
    P = {"AAAA02": (5, 6), "AAAB01": (3, 6), "AAAC01": (2, 6), "ABCD01": (10, 6), "ABCDEF01": (8, 7), "ABCDEG01": (8, 7), "ABCE01": (14, 6), "GABC01": (20, 8)}
    r = {}
    for p, (n, digits) in P.items():
        versions = [1, 2, 5, 1] if "DE" in p else [1]
        r[f"{p} contigs"] = p, [(gb(f"{p}{i + 1:0{digits}}", versions[i % len(versions)]), 100, i % 2) for i in range(n)], False
        r[f"{p} noversion"] = p, [(gb(f"{p}{i + 1:0{digits}}", 0), 90) for i in range(n)], False
        r[f"{p} scaffolds"] = p, [(gb(f"{p}S{i + 1:0{digits}}"), 5 + 300 * j, j % 2) for i in range(4) for j in range(2)], False
        for i in range(min(n, 4)):
            r[f"{p} contig {i + 1}"] = p, [(gb(f"{p}{i + 1:0{digits}}", versions[i % len(versions)]), 60 * j, j % 2) for j in range(3)], False
            r[f"{p} scaffold {i + 1}"] = p, [(gb(f"{p}S{i + 1:0{digits}}"), 30 + 10 * j, j % 2) for j in range(3)], False
        for i in range(3):
            r[f"{p} protein {i + 1}"] = p, [(gb(f"{p}P{i + 1:0{digits}}"), 3 * i)], True
    r["ABCDEG01 versions"] = "ABCDEG01", [(gb(f"ABCDEG01{i:07}", v), 20) for i in range(1, 9) for v in range(0, 7)], False
    for v in range(1, 7):
        r[f"ABCDEG01 version {v}"] = "ABCDEG01", [(gb("ABCDEG010000003", v), 20)], False
    r["ABCD01 gis"] = "ABCD01", [(f"gi {g}", 40) for g in (700100, 700105, 700111, 700120, 700140)], False
    r["ABCD01 one gi"] = "ABCD01", [("gi 700100", 40)], False
    r["ABCD01 gi protein"] = "ABCD01", [(f"gi {g}", 4) for g in range(700100, 700165)], True
    r["ABCD01 gi unknown"] = "ABCD01", [("gi 5", 40)], False
    r["ABCD01 names"] = "ABCD01", [(gnl("WGS:ABCD01", f"contig{i}"), 40) for i in range(1, 11)], False
    r["ABCD01 names noversion"] = "ABCD01", [(gnl("WGS:ABCD", f"CONTIG{i}"), 40) for i in range(1, 5)] + [(gnl("wgs:abcd", "scaffold1"), 40), (gnl("WGS:ABCD", 3), 10)], False
    r["ABCD01 names proteins"] = "ABCD01", [(gnl("WGS:ABCD", t), 7) for t in ("ABCD01_1_1", "abcd01_2_3", "alone", "replaced", "newer")], True
    r["ABCD01 name protein"] = "ABCD01", [(gnl("WGS:ABCD", "alone"), 7)], True
    r["ABCD01 name wrong"] = "ABCD01", [(gnl("TSA:ABCD", "contig1"), 40)], False
    r["ABCD01 name unknown"] = "ABCD01", [(gnl("WGS:ABCD", "contig99"), 40)], False
    r["ABCD01 name other"] = "ABCD01", [(gnl("SRA", "contig1"), 40)], False
    r["GABC01 names"] = "GABC01", [(gnl("TSA:GABC01", t), 40) for t in (101, 103, "00", "02", "107")], False
    r["ABCDEF01 names"] = "ABCDEF01", [(gnl("LAB:x", f"contig{i}"), 40) for i in range(1, 9)], False
    for p, letters, n, digits in (("ABCD01", "EAA", 46, 5), ("AAAA02", "EAB", 300, 5), ("ABCDEF01", "KAA", 16, 5), ("ABCDEG01", "KAB", 16, 5)):
        r[f"{p} proteins"] = p, [(gb(f"{letters}{i:0{digits}}", 0), i % 5) for i in range(1, n + 1)], True
        for i in (1, 2, 3, n // 2, n - 2, n - 1, n):
            for v in (0, 1, 2):
                r[f"{p} protein {letters}{i} {v}"] = p, [(gb(f"{letters}{i:0{digits}}", v), 5)], True
    r["ABCD01 kinds"] = "ABCD01", [(gb("ABCD01000001", 1, "embl"), 5), (gb("ABCD01000002", 1, "other"), 5), (gb("ABCD01000003", 1, "ddbj"), 5), (gb("ABCD01000004", 1, "tpg"), 5)], False
    for name, id in {"row": gb("ABCD01000099"), "scaffold": gb("ABCD01S000099"), "digits": gb("ABCD010000001"), "version": gb("ABCD01000001", 2), "zero": gb("ABCD01000000"), "project": gb("ABCD02000001"), "lower": gb("abcd01000001"),
                     "protein": gb("EAA00999"), "local": 'local str "ABCD01000001.1"', "name": 'genbank { name "x" }', "scaffoldversion": gb("ABCD01S000001", 2), "accession": gb("U12345"), "proteinrow": gb("ABCD01P000999"), "patent": gb("AAAC01000001")}.items():
        r[f"ABCD01 wrong {name}"] = "ABCD01", [(id, 5)], name.startswith("protein")
    r["AAAC01 migrated"] = "AAAC01", [(f"gi {g}", 40) for g in (950000, 950001)], False
    r["AAAC01 old protein"] = "AAAC01", [("gi 950002", 4)], True
    r["ABCE01 far"] = "ABCE01", [(gb("ABCE01000013"), i, i // 100 % 2) for i in (0, 9950, 19980, 20090, 50010, 130000, 149980, 154990, 199900)], False
    r["AAAA02 far"] = "AAAA02", [(gb("AAAA02000001"), i, i // 100 % 2) for i in (0, 65500, 99980, 131050, 262080, 262120, 399980, 524288, 599980, 699900)], False
    r["AAAA02 scaffold far"] = "AAAA02", [(gb("AAAA02S000001"), i, i // 100 % 2) for i in (0, 65500, 262120, 599980, 699970, 700090, 800000)], False
    r["AAAA02 gap edge"] = "AAAA02", [(gb("AAAA02000003"), i) for i in (262090, 262144, 262610, 299900)], False
    r["ABCDEH01 clipped"] = "ABCDEH01", [(gb("ABCDEH010000001"), i, i // 100 % 2) for i in (0, 930, 1100, 65500, 131000, 139930, 140290, 149800)], False
    r["both"] = "ABCD01 AAAA02", [(gb("ABCD01000001"), 5), (gb("AAAA02000002"), 131000), ("gi 700102", 30), ("gi 900000", 30)], False
    r["both proteins"] = "ABCD01 AAAA02", [(gb("EAA00004", 0), 5), (gb("EAB00010", 0), 1), ("gi 700110", 3), ("gi 900020", 3)], True
    return r


def make_cases(wgs, out, runs):
    archives = {}
    for name, (db, h, prot) in hits().items():
        archives[name] = path = f"{out}/wgs." + name.replace(" ", "_") + ".asn"
        archive(path, db, h, prot)
    # the files themselves
    for p in PROJECTS:
        yield f"blast_vdb_cmd {p} info", ["blast_vdb_cmd", "-db", p, "-info"], wgs, {}
        for fmt in ([], ["-outfmt", "%a %g %l %t"], ["-line_length", "33"]):
            yield f"blast_vdb_cmd {p} all {fmt[-1:]}", ["blast_vdb_cmd", "-db", p, "-entry", "all", *fmt], wgs, {}
        yield f"blast_vdb_cmd {p} entries", ["blast_vdb_cmd", "-db", p, "-entry", f"gb|{p}000001.1|,{p}000002.1,{p}000003,{p}0000004.1,{p}00000005.1,gi|700100,gi|900001,nothing"], wgs, {}
        yield f"blast_vdb_cmd {p} scaffolds", ["blast_vdb_cmd", "-db", p, "-entry", f"{p}S000001,EAA00001"], wgs, {}
        yield f"blast_vdb_cmd {p} paths", ["blast_vdb_cmd", "-db", p, "-paths"], wgs, {}
        yield f"blast_vdb_cmd {p} pathsall", ["blast_vdb_cmd", "-db", p, "-paths_all"], wgs, {}
    # searches with pieces of the project
    for p in PROJECTS:
        for prog, x in (("blastn_vdb", "n"), ("tblastn_vdb", "p")):
            q = f"{out}/{'ABCDEF01' if p == 'ABCDEG01' else p}.{x}"
            for name, opts in {"": [], "tab": ["-outfmt", TABLE], "5": ["-outfmt", "5"], "11": ["-outfmt", "11"], "8": ["-outfmt", "8"], "12": ["-outfmt", "12"], "17": ["-outfmt", "17"], "gis": ["-show_gis"], "html": ["-html"], "few": ["-num_descriptions", "3", "-num_alignments", "2"],
                               "deflines": ["-parse_deflines"], "path": None}.items():
                db = p if opts is not None else f"{wgs}/{p}"
                yield f"{prog} {p} {name}", [prog, "-db", db, "-query", q, *(opts or [])], wgs, {}
        yield f"blastn_vdb {p} short", ["blastn_vdb", "-db", p, "-query", f"{out}/{'ABCDEF01' if p == 'ABCDEG01' else p}.n", "-task", "blastn-short", "-outfmt", "6"], wgs, {}
        yield f"blastn_vdb {p} dynamic", ["blastn_vdb", "-db", p, "-query", f"{out}/{'ABCDEF01' if p == 'ABCDEG01' else p}.n"], runs, {"NCBI_CONFIG__WGS_LOADER__VOL_PATH": wgs}
    for prog, x in (("blastn_vdb", "n"), ("tblastn_vdb", "p")):
        for n in "14":
            yield f"{prog} several {n}", [prog, "-db", "ABCD01 GABC01 ABCE01", "-query", f"{out}/ABCD01.{x}", "-num_threads", n, "-outfmt", TABLE], wgs, {}
        yield f"{prog} with run", [prog, "-db", f"ABCD01 {runs}/SRR1190112", "-query", f"{out}/ABCD01.{x}", "-outfmt", TABLE], wgs, {}
        yield f"{prog} missing", [prog, "-db", "ZZZX01", "-query", f"{out}/ABCD01.{x}"], wgs, {}
        yield f"{prog} index", [prog, "-db", "ZZZZ79", "-query", f"{out}/ABCD01.{x}"], wgs, {}
    # archives
    for name, path in archives.items():
        base = ["blast_formatter_vdb", "-archive", path]
        for fmt in ("0", TABLE):
            yield f"blast_formatter_vdb {name} {fmt[0]}", base + ["-outfmt", fmt], wgs, {}
        one = " protein " in name and any(c.isdigit() for c in name.split()[-2][1:])
        if one:
            continue
        for fmt in ("5", "8", "11", "12", "16"):
            yield f"blast_formatter_vdb {name} {fmt}", base + ["-outfmt", fmt], wgs, {}
        yield f"blast_formatter_vdb {name} gis", base + ["-show_gis"], wgs, {}
        # projects by their accessions
        dynamic = {"NCBI_CONFIG__WGS_LOADER__VOL_PATH": wgs}
        yield f"blast_formatter_vdb {name} dynamic", base + ["-outfmt", TABLE], runs, dynamic
        yield f"blast_formatter_vdb {name} dynamic 0", base, runs, dynamic
        yield f"blast_formatter_vdb {name} dynamic index", base + ["-outfmt", TABLE], runs, {**dynamic, "NCBI_CONFIG__WGS__WGS_RANGE_INDEX": f"{wgs}/ZZZZ79"}
        yield f"blast_formatter_vdb {name} dynamic index2", base + ["-outfmt", TABLE], runs, {**dynamic, "NCBI_CONFIG__WGS__RESOLVER_WGS_RANGE_INDEX": "false", "NCBI_CONFIG__WGS__WGS_INDEX": f"{wgs}/ZZZZ99"}
        yield f"blast_formatter_vdb {name} dynamic noindex", base + ["-outfmt", TABLE], runs, {**dynamic, "NCBI_CONFIG__WGS__WGS_RANGE_INDEX": f"{wgs}/nothing"}
    # parameters
    for param in ("WGS_LOADER__MASTER_DESCR=false", "WGS_LOADER__RESOLVE_GIS=false", "WGS_LOADER__RESOLVE_PROT_ACCS=false", "WGS_LOADER__SPLIT_QUALITY_GRAPH=false", "WGS_LOADER__SPLIT_SEQUENCE=false", "WGS_LOADER__SPLIT_FEATURES=false",
                  "WGS_LOADER__KEEP_REPLACED=false", "WGS_LOADER__KEEP_MIGRATED=true", "WGS_LOADER__RETRY_COUNT=1", "WGS_LOADER__GC_SIZE=1", "WGS__CLIP_BY_QUALITY=false", "WGS__MASTER_DESCR=false", "WGS__USE_FULL_4NA_BLOCKS=true", "WGS__AMBIGUITY_CACHE_SIZE=1K"):
        k, v = param.split("=")
        for name in ("ABCD01 contigs", "ABCDEF01 contigs", "ABCDEG01 contigs", "ABCE01 far", "AAAA02 far", "AAAC01 contigs", "AAAB01 contigs", "ABCD01 gis", "ABCD01 proteins", "both"):
            yield f"blast_formatter_vdb param {param} {name}", ["blast_formatter_vdb", "-archive", archives[name], "-outfmt", TABLE], wgs, {"NCBI_CONFIG__" + k: v}
