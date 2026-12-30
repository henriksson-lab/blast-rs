#!/usr/bin/env python3
"""Compares the usage reports of NCBI's programs and ours, which go to a stand-in server on this computer.

usage.py NCBI_BIN OUR_BIN WORK_DIR [filter]     (WORK_DIR has the databases that cmp.py makes, in db/)

Nothing is ever sent to NCBI: all programs run in a sandbox that lets them connect to this computer only.
J: number of cases at a time. RELEASE: directories, separated by ':', with programs that NCBI_BIN lacks.
"""
import http.server, os, re, socketserver, subprocess, sys, threading, time
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlsplit

NCBI, OURS, WORK = (os.path.abspath(x) for x in sys.argv[1:4])
FILTER = sys.argv[4] if len(sys.argv) > 4 else ""
RELEASE = [x for x in os.environ.get("RELEASE", "").split(":") if x]
SANDBOX = '(version 1)(allow default)(deny network-outbound)(allow network-outbound (remote ip "localhost:*"))'
DB = WORK + "/db"
# for tests with these the program gets no server at all
GONE = "gone"


class Server(socketserver.ThreadingMixIn, http.server.HTTPServer):
    daemon_threads = True

    def __init__(self, fault):
        self.requests, self.fault = [], fault
        super().__init__(("127.0.0.1", 0), Handler)
        threading.Thread(target=self.serve_forever, args=(0.02,), daemon=True).start()


class Handler(http.server.BaseHTTPRequestHandler):
    def log_message(self, *args):
        pass

    def do_GET(self):
        s = self.server
        s.requests.append((self.command + " " + self.path + " " + self.request_version, sorted(f"{k}: {v}" for k, v in self.headers.items())))
        if s.fault == "drop":
            return self.connection.close()
        if s.fault == "slow":
            time.sleep(2)
        if s.fault == "redirect" and "again" not in self.path:
            self.send_response(302)
            self.send_header("Location", f"http://127.0.0.1:{s.server_address[1]}/again?x=1")
            self.end_headers()
            return
        self.send_response(int(s.fault) if s.fault.isdigit() else 200)
        self.send_header("Set-Cookie", "ncbi_sid=ABC; path=/")
        self.end_headers()
        self.wfile.write(b"ok\n")

    do_POST = do_GET


def cases():
    q, s = f"-query {DB}/pq.fa", f"-subject {DB}/pq.fa"
    n = f"-query {DB}/nq.fa"
    r = []
    def add(line, fault="", **env):
        program, _, args = line.partition(" ")
        r.append((program, args.split(), fault, env))
    P, N = f"{DB}/pdb", f"{DB}/ndb"
    for line in (
        f"blastp {q} {s}", f"blastp {q} -db {P}", f"blastp {q} -db {P} -outfmt 6 -evalue 1e-5 -num_threads 2 -mt_mode 1", f"blastp {q} -db {P} -num_threads 2 -max_target_seqs 7",
        f"blastp {q} -db {P} -task blastp-fast -comp_based_stats 0", f"blastp {q} -db {P} -remote -bogus", f"blastp {q} -db {DB}/none", "blastp", "blastp -version", "blastp -h", "blastp -help",
        f"blastp {q} -db {P} -outfmt 11 -out @OUT@/a.asn", f"blastp -query /dev/null -db {P}",
        f"blastn {n} -db {N}", f"blastn {n} -db {N} -task blastn -mt_mode 1 -num_threads 3", f"blastn {n} -subject {DB}/nq.fa -strand plus", f"blastn {n} -db {N} -perc_identity 200",
        f"blastx {n} -db {P}", f"blastx {n} {s} -outfmt 7", f"blastx {n} -db {P} -mt_mode 1 -num_threads 2", f"tblastn {q} -db {N}", f"tblastn {q} -db {N} -mt_mode 1 -num_threads 2",
        f"tblastx {n} -db {N}", f"psiblast {q} -db {P}", f"psiblast {q} -db {P} -num_iterations 3", f"psiblast {q} {s} -out_pssm @OUT@/p", f"deltablast {q} -db {P} -rpsdb {DB}/none",
        f"rpsblast {q} -db {DB}/none", f"rpstblastn {n} -db {DB}/none",
        f"makeblastdb -in {DB}/pq.fa -dbtype prot -out @OUT@/x", f"makeblastdb -in {DB}/nq.fa -dbtype nucl -parse_seqids -out @OUT@/x", f"makeblastdb -in {DB}/none -dbtype nucl -out @OUT@/x",
        f"makeblastdb -in {DB}/pq.fa -dbtype prot -out @OUT@/x -taxid 9606", "makeblastdb",
        f"blastdbcmd -db {P} -info", f"blastdbcmd -db {P} -entry all", f"blastdbcmd -db {P} -entry all -outfmt %a", f"blastdbcmd -db {P} -entry zzz", f"blastdbcmd -db {DB}/none -info", f"blastdbcmd -db {P} -tax_info",
        f"blastdbcheck -db {P} -dbtype prot", f"blastdbcheck -db {P} -dbtype prot -full", f"blastdbcheck -db {P} -dbtype prot -random 3", f"blastdbcheck -db {P} -dbtype prot -stride 2", f"blastdbcheck -db {P} -dbtype prot -ends 2",
        f"blastdb_aliastool -db {P} -dbtype prot -title t -out @OUT@/x", f"blastdb_aliastool -dblist {P} -dbtype prot -title t -out @OUT@/x", f"blastdb_aliastool -seqid_file_in {DB}/pq.fa -seqid_file_out @OUT@/x", "blastdb_aliastool",
        f"blastdbcp -db {P} -dbtype prot -out @OUT@/x", f"convert2blastmask -in {DB}/nq.fa -masking_algorithm dust -masking_options x -outfmt maskinfo_asn1_text -out @OUT@/x -parse_seqids",
        f"makeprofiledb -in {DB}/pq.fa -out @OUT@/x", f"makeclusterdb -in {P} -out @OUT@/x", f"blast_formatter -archive {DB}/pq.fa", "blast_formatter", f"blast_formatter -archive {DB}/none",
        f"dustmasker -in {DB}/nq.fa", f"segmasker -in {DB}/pq.fa", f"windowmasker -in {DB}/nq.fa -mk_counts", "blastdb_path -db x",
        f"magicblast {n} -db {N}", f"magicblast {n} -subject {DB}/nq.fa -outfmt tabular -num_threads 2", "magicblast", f"magicblast {n} -db {DB}/none", f"magicblast {n} -db {N} -bogus",
        "igblastn", "igblastp -help", f"igblastn {n} -bogus", f"igblastp {q} -germline_db_V {P}", f"igblastn {n} -germline_db_V {N} -germline_db_J {N} -germline_db_D {N} -organism human",
        f"psiblast -in_pssm {DB}/x.pssm -db {P}", f"tblastn -in_pssm {DB}/x.pssm -db {N}", f"blastn {n} -db {N} -gilist {DB}/none", f"tblastx {n} -subject {DB}/nq.fa", f"psiblast {q} -db {P} -bogus",
    ):
        add(line)
    base = f"blastp {q} {s} -outfmt 6"
    for fault in "404", "500", "503", "400", "302", "drop", "slow", "redirect", GONE:
        add(base, fault)
    for env in (
        dict(BLAST_USAGE_REPORT="false"), dict(BLAST_USAGE_REPORT="1"), dict(BLAST_USAGE_REPORT="maybe"), dict(DO_NOT_TRACK="1"), dict(DO_NOT_TRACK="0"), dict(DO_NOT_TRACK="false"), dict(DO_NOT_TRACK="x"),
        dict(DO_NOT_TRACK=""), dict(BLAST_DOCKER="1"), dict(BLAST_ELB_JOB_ID="a job/1,2;x y&z=ä%", BLAST_ELB_BATCH_NUM="7", BLAST_ELB_VERSION="1.2.3 (b)"), dict(BLAST_ELB_BATCH_NUM="x7"),
        dict(NCBI_USAGE_REPORT_APPNAME="my app"), dict(NCBI_USAGE_REPORT_APPVERSION="9.9"), dict(NCBI_USAGE_REPORT_ENABLED="false"), dict(NCBI_USAGE_REPORT_ENABLED="true", BLAST_USAGE_REPORT="false"),
        dict(NCBI_USAGE_REPORT_MAXQUEUESIZE="5"), dict(NCBI_USAGE_REPORT_WAIT_TIMEOUT="0.5"), dict(NCBI_USAGE_REPORT_CONN_MAX_TRY="4"), dict(NCBI_USAGE_REPORT_CONN_TIMEOUT="1"), dict(CONN_MAX_TRY="2"),
    ):
        add(base, **env)
        add("makeblastdb -version", **env)
    add(base, "503", CONN_MAX_TRY="2")
    for url in "/a b", "/s%20t/+x", "/stat?a=1&amp;b=2&&c&=d&e=f=g", "/stat#frag ment", "", "/%zz%4", "/stat;x=1?q=a+b%2B%26", "/st\u00e4t":
        add(base, NCBI_USAGE_REPORT_URL="http://127.0.0.1:@PORT@" + url)
    for url in "http://u:p@127.0.0.1:@PORT@/x", "http://u%40v@127.0.0.1:@PORT@/x", "HTTP://127.0.0.1:@PORT@/x", "127.0.0.1:@PORT@/x", "//127.0.0.1:@PORT@/x", "http:/x", "x", "http://127.0.0.1:99999/x", "http://127.0.0.1:a/", "http://[::1/", "ftp://127.0.0.1/":
        add(base, NCBI_USAGE_REPORT_URL=url)
    return r


def normal(data, side, port):
    data = data.replace(b"/%s/" % side.encode(), b"/SIDE/").replace(b":%d" % port, b":PORT")
    for x in [NCBI, OURS] + RELEASE:
        data = data.replace(x.encode() + b"/", b"")
    data = re.sub(rb'"[^"\n]*", line \d+: ', b"", data)
    data = re.sub(rb"run_time=[0-9.]+|in [0-9.]+ seconds|current time: .*", b"N", data)
    data = re.sub(rb"(\(C\w+::[\w ]+\)) ncbi::[\w:]+\(\) - ", rb"\1 - ", data)
    # what the C++ library and ours say about an exception that nothing catches
    return re.sub(rb"(?s)^(libc\+\+abi: )?(terminating due to uncaught exception of type ncbi::\w+: ).*?(\([\w: ]+\)) (?:ncbi::\S+ )?- ", rb"\2\3 ", data)


def request(req, side, port):
    line, headers = req
    text = "\n".join([line] + [h for h in headers if not re.match("(?i)(ncbi-[sp]h?id|date):", h)])
    text = text.replace(f":{port}", ":PORT").replace(f"/{side}/", "/SIDE/")
    text = re.sub(r"run_time=[0-9.]+", "run_time=N", text)
    # our build of NCBI's magicblast is in the package of BLAST
    text = re.sub(r"version=[0-9.]+(.*version=1\.7\.2)", r"version=N\1", text)
    # the programs of the remote searches tell the platform too, which is that of the build
    return text


def one(i, case):
    program, args, fault, env = case
    result = {}
    for side, where in ("ncbi", NCBI), ("rust", OURS):
        if side == "ncbi" and not os.path.exists(f"{NCBI}/{program}"):
            where = next(x for x in RELEASE if os.path.exists(f"{x}/{program}"))
        out = f"{WORK}/usage/{i}/{side}"
        os.makedirs(out, exist_ok=True)
        server = Server(fault)
        port = server.server_address[1]
        if fault == GONE:
            server.shutdown()
            server.server_close()
        e = {"PATH": "/usr/bin:/bin", "HOME": WORK + "/usage", "NCBI_USAGE_REPORT_URL": f"http://127.0.0.1:{port}/stat", "BLAST_USAGE_REPORT": "true", **{k: v.replace("@PORT@", str(port)) for k, v in env.items()}}
        cmd = [f"{where}/{program}"] + [a.replace("@OUT@", out) for a in args]
        t = time.time()
        try:
            r = subprocess.run(["/usr/bin/sandbox-exec", "-p", SANDBOX] + cmd, stdin=subprocess.DEVNULL, capture_output=True, env=e, timeout=40)
            code, stderr = r.returncode, normal(r.stderr, side, port)
        except subprocess.TimeoutExpired:
            code, stderr = "timeout", b""
        if fault != GONE:
            server.shutdown()
            server.server_close()
        requests = [request(x, side, port) for x in server.requests]
        with open(f"{out}/requests", "w") as f:
            f.write("\n\n".join(requests) + "\n")
        with open(f"{out}/stderr", "wb") as f:
            f.write(stderr)
        result[side] = dict(code=code, requests=requests, stderr=stderr, slow=time.time() - t > 1.5 if fault == "slow" else None)
    return i, case, [k for k in result["ncbi"] if result["ncbi"][k] != result["rust"][k]], len(result["ncbi"]["requests"])


if __name__ == "__main__":
    subprocess.run(["rm", "-rf", WORK + "/usage"])
    todo = [(i, c) for i, c in enumerate(cases()) if FILTER in " ".join([c[0]] + c[1] + [c[2]] + [f"{k}={v}" for k, v in c[3].items()])]
    bad = sent = 0
    with ThreadPoolExecutor(int(os.environ.get("J", 8))) as pool:
        for i, (program, args, fault, env), diff, n in pool.map(lambda x: one(*x), todo):
            sent += n
            if diff:
                bad += 1
                print(f"{i}  {program} {' '.join(args)} {fault} {env or ''}: DIFFERENT {' '.join(diff)}".replace(DB + "/", ""))
    print(f"{bad} of {len(todo)} cases are different; NCBI's programs sent {sent} reports")
