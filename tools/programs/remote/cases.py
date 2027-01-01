"""The searches that cmp.py compares."""
import os, random, re

AA = "ACDEFGHIKLMNPQRSTVWY"
CODON = dict(A="GCT", C="TGC", D="GAT", E="GAA", F="TTC", G="GGT", H="CAT", I="ATC", K="AAA", L="CTG", M="ATG", N="AAC", P="CCG", Q="CAG", R="CGT", S="AGC", T="ACC", V="GTT", W="TGG", Y="TAC")


def write(name, seqs):
    with open(name, "w") as f:
        for title, s in seqs:
            f.write(f">{title}\n" + "".join(s[i:i + 70] + "\n" for i in range(0, len(s), 70)))


def mutate(r, s, rate, letters):
    out = []
    for c in s:
        x = r.random()
        if x < rate:
            out.append(r.choice(letters))
        elif x < rate * 1.1:
            pass
        elif x < rate * 1.2:
            out += [c, r.choice(letters)]
        else:
            out.append(c)
    return "".join(out)


def databases(work, run):
    import os
    d = work + "/db"
    if os.path.exists(d + "/done"):
        return
    os.makedirs(d, exist_ok=True)
    r = random.Random(5)
    prot = ["M" + "".join(r.choice(AA) for _ in range(r.randint(80, 400))) for _ in range(60)]
    prot += [mutate(r, p, 0.3, AA) for p in prot[:20] for _ in range(2)]
    nucl = ["".join(CODON[c] for c in p) for p in prot]
    comp = str.maketrans("ACGT", "TGCA")
    nucl = [n if i % 3 else n[::-1].translate(comp) for i, n in enumerate(nucl)]
    write(d + "/p.fa", [(f"ref|NP_{100000 + i}.1| protein {i} [Homo sapiens]", s) for i, s in enumerate(prot)])
    write(d + "/n.fa", [(f"ref|NM_{100000 + i}.1| gene {i}", s) for i, s in enumerate(nucl)])
    for t, k in ("p", "prot"), ("n", "nucl"):
        x = run(["makeblastdb", "-in", f"{d}/{t}.fa", "-dbtype", k, "-out", f"{d}/{t}db", "-parse_seqids", "-title", "test " + k])
        assert x.returncode == 0, x.stderr
    write(d + "/pq.fa", [("query1 first", mutate(r, prot[0], 0.15, AA)), ("query2 none", "".join(r.choice(AA) for _ in range(100))), ("query3 third", mutate(r, prot[7], 0.2, AA))])
    write(d + "/nq.fa", [("query1 first", mutate(r, nucl[0], 0.05, "ACGT")), ("query2 none", "".join(r.choice("ACGT") for _ in range(200))), ("query3 third", mutate(r, nucl[7], 0.08, "ACGT"))])
    low = mutate(r, nucl[1], 0.04, "ACGT")
    write(d + "/nlow.fa", [("low case masks", low[:40] + low[40:90].lower() + low[90:300] + low[300:330].lower() + low[330:]), ("other", low[:200] + low[200:250].lower() + low[250:])])
    write(d + "/ps.fa", [(f"subj{i} title", s) for i, s in enumerate(prot[20:23] + prot[60:62] + prot[74:75])])
    write(d + "/ns.fa", [(f"subj{i} title", s) for i, s in enumerate(nucl[20:23] + nucl[60:62] + nucl[74:75])])
    write(d + "/pknown.fa", [("ref|NP_100003.1| protein 3 [Homo sapiens]", prot[3])])
    x = run(["psiblast", "-query", d + "/pq.fa", "-db", "pdb", "-num_iterations", "2", "-out_pssm", d + "/x.pssm", "-out", "/dev/null"])
    open(d + "/done", "w").close()


class Case:
    """`local`: arguments of the local search that makes the results; `remote`: arguments for the remote one"""

    def __init__(self, program, args, remote="", local="", env={}, setup=None, results=None):
        self.program, self.args, self.env = program, args.split(), env
        # the local search that makes the results, if it is another one
        self.results = results.split() if results else [program] + self.args
        self.remote = ["-remote"] + remote.split()
        self.local = local.split()
        self.setup = setup or (lambda *a: None)

    def __str__(self):
        return " ".join([self.program] + self.args + self.remote + [f"{k}={v}" for k, v in self.env.items()] + ([self.setup.__name__] if self.setup.__name__ != "<lambda>" else []))


def no_results(where, text, request, binary):
    binary("Blast4-reply ::= { body get-search-results { } }", "get-search-results.1")


class Rid(Case):
    """a report for a request that was made before"""

    def __init__(self, results, args="", setup=None):
        super().__init__("blast_formatter", "-rid TESTRID1 " + args, setup=setup, results=results)
        self.remote = []

    def __str__(self):
        return super().__str__() + " of " + " ".join(self.results)


class Archive(Rid):
    """a report of an archive whose database only the server has"""

    def __init__(self, results, args="", env={}):
        super().__init__(results, args)
        self.args, self.env = ["-archive", "@WHERE@/archive.asn"] + args.split(), env


def bad_rid(where, text, request, binary):
    binary('Blast4-reply ::= { errors { { code 2052, message "bad_request_id: no such request" } }, body get-search-results { } }', "get-search-results.1")


def pending_rid(where, text, request, binary):
    binary('Blast4-reply ::= { errors { { code 2053, message "still running" } }, body get-search-results { } }', "get-search-results.1")


def pending(where, text, request, binary):
    """still running at first, then there are results"""
    import os
    os.rename(where + "/get-search-results.1.bin", where + "/get-search-results.2.bin")
    binary('Blast4-reply ::= { errors { { code 2053 } }, body get-search-results { } }', "get-search-results.1")


def with_pssm(where, text, request, binary):
    """the reply has a PSSM, too; it is from a local search with two iterations"""
    pssm = open(os.path.dirname(where) + "/db/x1.pssm").read().partition("::=")[2].strip()
    results = text[text.index("\n  results ") + 11:]
    depth = 0
    for i, c in enumerate(results):
        depth += (c == "{") - (c == "}")
        if c == "}" and depth == 0:
            break
    binary("Blast4-reply ::= { body get-search-results " + results[:i].rstrip() + ",\n pssm " + pssm + " } }", "get-search-results.1")


def warnings(where, text, request, binary):
    binary('Blast4-reply ::= { errors { { code 1024, message "some option is unknown" }, { code 1024, message "nt is now CORE_NT here" }, { code 1024 } }, body queue-search { request-id "TESTRID1" } }', "queue-search.1")


def refused(where, text, request, binary):
    binary('Blast4-reply ::= { errors { { code 2051, message "no such database" }, { code 2048 }, { code 2050, message "x" }, { code 2049, message "y" } }, body queue-search { } }', "queue-search.1")


def failed(where, text, request, binary):
    binary('Blast4-reply ::= { errors { { code 2048, message "out of memory" } }, body get-search-results { } }', "get-search-results.1")


def other_reply(where, text, request, binary):
    binary('Blast4-reply ::= { body get-queries { queries bioseq-set { seq-set { } } } }', "get-search-results.1")


def other_reply_first(where, text, request, binary):
    binary('Blast4-reply ::= { body get-search-results { } }', "queue-search.1")


def http(status, headers=""):
    def error(where, text, request, binary):
        with open(where + "/queue-search.1.bin", "w") as f:
            f.write(f"HTTP/1.1 {status}\r\n{headers}Content-Length: 5\r\nConnection: close\r\n\r\nerror")
    error.__name__ = "http_" + re.sub(r"\W+", "_", status + headers)
    return error


def garbage(where, text, request, binary):
    with open(where + "/queue-search.1.bin", "wb") as f:
        f.write(b"0\x80garbage")


def cut(where, text, request, binary):
    d = open(where + "/get-search-results.1.bin", "rb").read()
    with open(where + "/get-search-results.1.bin", "wb") as f:
        f.write(d[:len(d) // 2])


def glitch(where, text, request, binary):
    """the first try fails, the second one is good"""
    import os
    os.rename(where + "/queue-search.1.bin", where + "/queue-search.2.bin")
    http("503 Service Unavailable")(where, text, request, binary)


CASES = []
for fmt in "0", "1", "3", "5", "6", "7", "10", "11", "13", "15", "17":
    CASES.append(Case("blastn", "-query db/nq.fa -db ndb", f"-outfmt {fmt}"))
    if fmt != "17":
        CASES.append(Case("blastp", "-query db/pq.fa -db pdb", f"-outfmt {fmt}"))
CASES += [
    Case("blastx", "-query db/nq.fa -db pdb"),
    Case("tblastn", "-query db/pq.fa -db ndb"),
    Case("tblastx", "-query db/nq.fa -db ndb"),
    Case("blastx", "-query db/nq.fa -db pdb", "-outfmt 11"),
    Case("tblastn", "-query db/pq.fa -db ndb", "-outfmt 11"),
    Case("tblastx", "-query db/nq.fa -db ndb", "-outfmt 11"),
    Case("psiblast", "-query db/pq.fa -db pdb"),
    Case("psiblast", "-query db/pq.fa -db pdb", "-outfmt 11"),
    Case("psiblast", "-query db/pq.fa -db pdb", "-out_ascii_pssm @OUT@/ascii -out_pssm @OUT@/pssm"),
    Case("psiblast", "-in_pssm db/x.pssm -db pdb"),
    Case("tblastn", "-in_pssm db/x.pssm -db ndb", results="tblastn -query db/pq.fa -db ndb"),
    # options and what is sent of the queries
    Case("blastn", "-query db/nq.fa -db ndb", "-entrez_query Homo[orgn]"),
    Case("blastp", "-query db/pq.fa -db pdb", "-entrez_query NOT@x -outfmt 6"),
    Case("blastn", "-query db/nlow.fa -db ndb -lcase_masking"),
    Case("blastx", "-query db/nlow.fa -db pdb -lcase_masking"),
    Case("tblastx", "-query db/nlow.fa -db ndb -lcase_masking", "-outfmt 7"),
    Case("blastn", "-query db/nq.fa -db ndb -query_loc 20-400"),
    Case("blastp", "-query db/pknown.fa -db pdb -parse_deflines"),
    Case("blastp", "-query db/pknown.fa -db pdb -parse_deflines -query_loc 5-60", "-outfmt 11"),
    Case("blastn", "-query db/nq.fa -db ndb -task blastn -reward 2 -penalty -3 -gapopen 5 -gapextend 2 -word_size 11 -evalue 1e-5 -dust no"),
    Case("blastn", "-query db/nq.fa -db ndb -task dc-megablast -strand plus -max_target_seqs 7"),
    Case("blastn", "-query db/nq.fa -db ndb -perc_identity 80 -qcov_hsp_perc 20 -max_hsps 1 -xdrop_gap 25"),
    Case("blastn", "-query db/nq.fa -db ndb -task blastn-short -ungapped"),
    Case("blastp", "-query db/pq.fa -db pdb -matrix BLOSUM45 -comp_based_stats 0 -seg yes -threshold 14 -window_size 30"),
    Case("blastp", "-query db/pq.fa -db pdb -task blastp-short -culling_limit 2"),
    Case("blastp", "-query db/pq.fa -db pdb -best_hit_overhang 0.1 -best_hit_score_edge 0.1 -dbsize 100000 -searchsp 5000000"),
    Case("blastx", "-query db/nq.fa -db pdb -query_gencode 4 -strand minus -sum_stats false"),
    Case("tblastn", "-query db/pq.fa -db ndb -db_gencode 11 -max_intron_length 500 -soft_masking true -seg yes"),
    Case("psiblast", "-query db/pq.fa -db pdb -inclusion_ethresh 0.01 -pseudocount 5"),
    # subject sequences
    Case("blastp", "-query db/pq.fa -subject db/ps.fa"),
    Case("blastn", "-query db/nq.fa -subject db/ns.fa", "-outfmt 7"),
    Case("blastx", "-query db/nq.fa -subject db/ps.fa", "-outfmt 11"),
    Case("tblastn", "-query db/pq.fa -subject db/ns.fa"),
    Case("tblastn", "-in_pssm db/x.pssm -subject db/ns.fa", results="tblastn -query db/pq.fa -subject db/ns.fa"),
    Case("blastn", "-query db/nq.fa -db ndb", "-export_search_strategy @OUT@/strategy"),
    # what a server can say
    Case("blastn", "-query db/nq.fa -db ndb", setup=pending),
    Case("blastp", "-query db/pq.fa -db pdb", setup=warnings),
    Case("blastp", "-query db/pq.fa -db pdb", "-outfmt 5", setup=warnings),
    Case("blastn", "-query db/nq.fa -db ndb", setup=refused),
    Case("blastn", "-query db/nq.fa -db ndb", "-outfmt 6", setup=refused),
    Case("blastn", "-query db/nq.fa -db ndb", setup=failed),
    Case("blastn", "-query db/nq.fa -db ndb", "-outfmt 11", setup=failed),
    Case("blastn", "-query db/nq.fa -db ndb", setup=other_reply),
    Case("blastn", "-query db/nq.fa -db ndb", setup=other_reply_first),
    Case("blastn", "-query db/nq.fa -db ndb", setup=garbage),
    Case("blastn", "-query db/nq.fa -db ndb", setup=cut),
    Case("blastn", "-query db/nq.fa -db ndb", setup=glitch),
    Case("blastn", "-query db/nq.fa -db ndb", setup=http("404 Not Found")),
    Case("blastn", "-query db/nq.fa -db ndb", setup=http("500 Internal Server Error")),
    Case("blastn", "-query db/nq.fa -db ndb", setup=http("200 OK", "X-NCBI-Retry-Stop: maintenance\r\n")),
    Case("blastn", "-query db/nq.fa -db ndb", setup=http("302 Found", "Location: /elsewhere\r\n")),
    Case("blastn", "-query db/nq.fa -db ndb", env={"BLAST4_DISK_CACHE": "ON"}),
    Case("blastn", "-query db/nq.fa -db ndb", env={"BLAST4_DISK_CACHE": "ON"}, setup=pending),
    Case("blastn", "-query db/nq.fa -db ndb", env={"HTTP_X_FORWARDED_FOR_IPV6": "::1"}),
    Case("blastn", "-query db/nq.fa -db ndb", env={"BLAST4__RPC_CLIENT__MAX_TRY": "1"}, setup=garbage),
]

for fmt in "0", "2", "5", "6", "7", "11", "15":
    CASES.append(Rid("blastn -query db/nq.fa -db ndb", "-outfmt " + fmt))
    CASES.append(Rid("blastp -query db/pq.fa -db pdb", "-outfmt " + fmt))
CASES += [
    Rid("blastx -query db/nq.fa -db pdb"),
    Rid("tblastn -query db/pq.fa -db ndb"),
    Rid("tblastx -query db/nq.fa -db ndb"),
    Rid("psiblast -query db/pq.fa -db pdb"),
    Rid("blastn -query db/nq.fa -db ndb -task blastn -dust no -reward 2 -penalty -3", "-outfmt 17"),
    Rid("blastn -query db/nlow.fa -db ndb -lcase_masking", "-html"),
    Rid("blastp -query db/pq.fa -subject db/ps.fa"),
    Rid("blastn -query db/nq.fa -subject db/ns.fa", "-outfmt 7"),
    Rid("tblastn -query db/pq.fa -subject db/ns.fa", "-outfmt 11"),
    Rid("blastn -query db/nq.fa -db ndb", setup=bad_rid),
    Rid("blastn -query db/nq.fa -db ndb", setup=pending_rid),
    Rid("blastn -query db/nq.fa -db ndb", setup=failed),
    Rid("blastn -query db/nq.fa -db ndb", setup=no_results),
    Rid("blastn -query db/nq.fa -db ndb", "-outfmt 11", setup=failed),
    Case("blastn", "-query db/nq.fa -db ndb", setup=no_results),
    # several databases, unknown ones, and none given
    Case("blastn", "-query db/nq.fa -db", "nosuch", results="blastn -query db/nq.fa -db ndb"),
    Case("blastp", "-query db/pq.fa -db pdb,pdb -outfmt 0", results="blastp -query db/pq.fa -db pdb"),
    Case("blastn", "-query db/nq.fa", results="blastn -query db/nq.fa -db ndb"),
    Case("blastn", "-query db/none.fa -db ndb", results="blastn -query db/nq.fa -db ndb"),
]

for results in "blastn -query db/nq.fa -db ndb", "blastp -query db/pq.fa -db pdb", "blastx -query db/nq.fa -db pdb", "tblastn -query db/pq.fa -db ndb", "psiblast -query db/pq.fa -db pdb":
    for args in ("", "-outfmt 1", "-outfmt 3", "-outfmt 5", "-outfmt 6", "-outfmt 7", "-outfmt 11", "-outfmt 13 -out @OUT@/x", "-outfmt 15", "-outfmt 17", "-html -show_gis", "-max_target_seqs 2", "-num_alignments 1 -num_descriptions 3"):
        CASES.append(Archive(results, args))
    CASES += [Archive(results, env={"NCBI_CONFIG__BLAST__DATA_LOADERS": x}) for x in ("none", "blastdb", "genbank", "blastdb,genbank")]


def dispatcher(lines, status="200 OK"):
    def write(where, text, request, binary):
        with open(where + "/dispatcher.txt", "w") as f:
            f.write(f"HTTP/1.0 {status}\n" + "".join(x + "\n" for x in lines))
    write.__name__ = "dispatcher " + "; ".join([status] + lines)
    return write


PLAIN = "Server-Info-1: HTTP @HTTP PATH L=no R=1000.00 T=30"
SECURE = "Server-Info-1: HTTP @HTTPS PATH L=no R=1000.00 $=yes T=30"
DISPATCHER = [Case("blastn", "-query db/nq.fa -db ndb", setup=dispatcher(*x)) for x in [
    ([SECURE],),
    ([PLAIN],),
    ([SECURE, PLAIN.replace("-1:", "-2:").replace("1000", "0.001")],),
    (["Server-Info-1: STANDALONE @HTTPS L=no R=1000.00 T=30"],),
    (["Server-Info-1: HTTP_POST @HTTPS PATH R=500 $=yes T=30", "Server-Info-2: HTTP_GET @HTTPS PATH R=2000 $=yes T=30"],),
    ([SECURE.replace("R=1000.00", "R=0.00")],),
    (["Dispatcher-Failures: no such service"], "404 Not Found"),
    (["Dispatcher-Messages: be patient", SECURE],),
    ([], "204 No Content"),
    ([], "500 Internal Server Error"),
    (["Location: https://localhost:1/x"], "302 Found"),
    (["nonsense"],),
]]
DISPATCHER += [
    Case("blastp", "-query db/pq.fa -db pdb", "-outfmt 6", setup=dispatcher([SECURE])),
    Case("blastn", "-query db/nq.fa -db ndb", env={"BLAST4_CONN_HOST": "127.0.0.1"}, setup=dispatcher([SECURE])),
    Case("blastn", "-query db/nq.fa -db ndb", env={"CONN_STATELESS": "1", "CONN_MAX_TRY": "1"}, setup=dispatcher([PLAIN])),
    Case("blastn", "-query db/nq.fa -db ndb", env={"CONN_PORT": "1"}, setup=dispatcher([PLAIN])),
    Case("blastn", "-query db/nq.fa -db ndb", env={"CONN_HTTP_VERSION": "1"}, setup=dispatcher([SECURE])),
]


def more(work, run, delta, ig):
    """`delta`: domain database for deltablast; `ig`: a directory with IgBLAST's data and `db`, and its queries h.fa and hp.fa"""
    r = random.Random(9)
    d = work + "/db"
    for name, queries, letters, kind, id in ("ign", "h.fa", "ACGT", "nucl", "NM"), ("igp", "hp.fa", AA, "prot", "NP"):
        seqs = [(x.partition("\n")[0], x.partition("\n")[2].replace("\n", "")) for x in open(f"{ig}/{queries}").read().split(">")[1:]]
        write(f"{d}/{name}q.fa", seqs[:6])
        write(f"{d}/{name}1.fa", seqs[:1])
        subjects = [s for _, s in seqs[:6] for _ in range(3)] + [s for _, s in seqs[6:60]]
        made = open(f"{d}/{name}.fa").read() if os.path.exists(f"{d}/{name}.{kind[0]}db") else None
        write(f"{d}/{name}.fa", [(f"ref|{id}_{200000 + i}.1| subject {i} [Homo sapiens]", mutate(r, s.replace("N", "A"), 0.03, letters)) for i, s in enumerate(subjects)])
        if open(f"{d}/{name}.fa").read() == made:  # the same database is there
            continue
        x = run(["makeblastdb", "-in", f"{d}/{name}.fa", "-dbtype", kind, "-out", f"{d}/{name}", "-parse_seqids", "-title", "all of " + name])
        assert x.returncode == 0, x.stderr
    write(d + "/pq1.fa", [("query1 first", open(d + "/pq.fa").read().split(">")[1].partition("\n")[2].replace("\n", ""))])
    run(["psiblast", "-query", d + "/pq1.fa", "-db", "pdb", "-num_iterations", "2", "-out_pssm", d + "/x1.pssm", "-out", "/dev/null"])
    cases = []
    for args in ("", "-outfmt 5", "-outfmt 6", "-outfmt 7", "-outfmt 11", "-outfmt 15", "-out_ascii_pssm @OUT@/ascii -out_pssm @OUT@/pssm", "-evalue 1e-5 -pseudocount 5 -inclusion_ethresh 0.01", "-domain_inclusion_ethresh 0.01",
                 "-comp_based_stats 0", "-num_iterations 2", "-show_domain_hits", "-export_search_strategy @OUT@/strategy"):
        for q in "pq1", "pq", "pknown":
            cases.append(Case("deltablast", f"-query db/{q}.fa -db pdb", f"-rpsdb {delta} {args}", f"-rpsdb {delta}"))
    for setup in no_results, bad_rid, failed, refused:
        cases.append(Case("deltablast", "-query db/pq1.fa -db pdb", f"-rpsdb {delta}", f"-rpsdb {delta}", setup=setup))
    cases.append(Case("deltablast", "-query db/pq1.fa -subject db/ps.fa", f"-rpsdb {delta}", f"-rpsdb {delta}"))
    g = f"{ig}/db/airr_c_human/airr_c_human_ig"
    V = f"-organism human -germline_db_V {g}.V"
    N = f"{V} -germline_db_J {g}.J -germline_db_D {g}h.D -auxiliary_data {ig}/optional_file/human_gl.aux"
    P = f"-organism human -germline_db_V {ig}/internal_data/human/human_V"
    # IgBLAST looks for the database here, too
    env = {"IGDATA": ig, "BLASTDB": d}
    for q in "q", "1":
        for args in ("", "-outfmt 3", "-outfmt 4 -show_translation", "-outfmt 7", "-outfmt 19", "-evalue 1e-20", "-num_alignments 3 -num_descriptions 2", "-focus_on_V_segment", "-num_alignments_V 1", "-num_clonotype 0",
                     "-domain_system kabat", "-strand plus", "-extend_align5end -extend_align3end"):
            cases.append(Case("igblastn", f"-query db/ign{q}.fa -db ign {N}", args, env=env, results=f"blastn -query db/ign{q}.fa -db ign"))
            if args not in ("-outfmt 4 -show_translation", "-outfmt 19", "-num_clonotype 0", "-strand plus") and "extend" not in args:
                cases.append(Case("igblastp", f"-query db/igp{q}.fa -db igp {P}", args, env=env, results=f"blastp -query db/igp{q}.fa -db igp"))
    for setup in no_results, bad_rid, failed, refused, warnings:
        cases.append(Case("igblastn", f"-query db/ign1.fa -db ign {N}", env=env, results="blastn -query db/ign1.fa -db ign", setup=setup))
        cases.append(Case("igblastp", f"-query db/igp1.fa -db igp {P}", env=env, results="blastp -query db/igp1.fa -db igp", setup=setup))
    cases.append(Case("igblastn", f"-query db/ign1.fa -db ign {N}", env={"IGDATA": ig}, results="blastn -query db/ign1.fa -db ign"))
    cases.append(Case("igblastp", f"-query db/igp1.fa -db igp {P}", env={"IGDATA": ig}, results="blastp -query db/igp1.fa -db igp"))
    for args in "-outfmt 11", "-out_ascii_pssm @OUT@/ascii -out_pssm @OUT@/pssm", "-outfmt 0 -out_pssm @OUT@/pssm", "-save_pssm_after_last_round -out_pssm @OUT@/pssm", "-outfmt 11 -out_ascii_pssm @OUT@/ascii":
        for q in "pq1", "pknown":
            cases.append(Case("deltablast", f"-query db/{q}.fa -db pdb", f"-rpsdb {delta} {args}", f"-rpsdb {delta}", setup=with_pssm))
            cases.append(Case("psiblast", f"-query db/{q}.fa -db pdb", args, setup=with_pssm))
    cases.append(Case("igblastn", f"-query db/ignq.fa {N}", env=env, results="blastn -query db/ignq.fa -db ign"))
    return cases
