"""Compares remote searches of NCBI's programs and of this one with the stand-in server.py. No other machine is contacted: every program
runs in a sandbox that only allows connections to this one.

usage: cmp.py <directory with NCBI's programs> <directory with ours> <work directory> [filter]
With the variable DISPATCHER, a directory with programs of NCBI that can use TLS, a few searches are done as a user does them, where the
programs first ask NCBI's dispatcher for a server.
With DELTA, a domain database, and IG, a directory with IgBLAST's data, `bin` with its programs, `db` and queries, deltablast and IgBLAST are compared.
"""
import collections, os, random, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import asn, cases

NCBI, OURS, WORK = map(os.path.abspath, sys.argv[1:4])
TLS = os.environ.get("DISPATCHER")
DELTA, IG = os.environ.get("DELTA"), os.environ.get("IG")
FILTER = sys.argv[4] if len(sys.argv) > 4 else ""
SANDBOX = "(version 1)(allow default)(deny network-outbound)(allow network-outbound (remote ip \"localhost:*\"))"
asn.NCBI = NCBI
ENV = {"PATH": "/usr/bin:/bin", "BLASTDB": WORK + "/db", "HOME": WORK + "/home", "NCBI_DONT_USE_NCBIRC": "1", "BLAST_USAGE_REPORT": "false"}


def sh(cmd, env={}, **kw):
    return subprocess.run(["/usr/bin/sandbox-exec", "-p", SANDBOX] + cmd, stdin=subprocess.DEVNULL, capture_output=True, env={**ENV, **env}, cwd=WORK, timeout=580, **kw)


def binary(where, text, name):
    """a value in ASN.1 as text to the file with the binary one"""
    with open(f"{where}/{name}.bin", "wb") as f:
        f.write(asn.binary(text))


def member(text, name):
    """the member of an archive in ASN.1 as text, with its braces"""
    i = text.index(f"\n  {name} ") + len(name) + 3
    i = text.index("{", i)
    depth, p, quoted = 0, i, False
    while True:
        c = text[p]
        if c == '"':
            quoted = not quoted
        elif not quoted and c in "{}":
            depth += 1 if c == "{" else -1
            if depth == 0:
                return text[i:p + 1]
        p += 1


def members(text):
    """the members of a value that has them at an indentation of 6"""
    parts = re.split(r"\n      (?=[a-z])", text)[1:]
    r = {}
    for p in parts:
        name, _, value = p.partition(" ")
        r[name] = re.sub(r",\s*$", "", value)
    last = list(r)[-1]
    r[last] = re.sub(r"\s*}?\s*$", "", r[last])
    return r


def prepare(where, c):
    """makes the replies of the server for the case"""
    os.makedirs(where)
    binary(where, 'Blast4-reply ::= { body queue-search { request-id "TESTRID1" } }', "queue-search.1")
    archive = where + "/archive.asn"
    r = sh([NCBI + "/" + c.results[0]] + c.results[1:] + c.local + ["-outfmt", "11", "-out", archive])
    if r.returncode:
        raise Exception("local search: " + r.stderr.decode()[:500])
    text = open(archive, encoding="latin-1").read()
    results = member(text, "results")
    binary(where, "Blast4-reply ::= { body get-search-results " + results + " }", "get-search-results.1")
    body = member(text, "request")
    request = body[body.index("body queue-search") + 17:body.rindex("}")]
    info = members(request)
    subject = info.pop("subject")
    if subject.startswith("database"):
        kind = "protein" if '"pdb"' in subject else "nucleotide"
        database = f'{{ name {subject[8:]}, type {kind} }}'
        info_reply = "{ }"
    else:
        database = '{ name "n/a", type unknown }'
        info_reply = '{ { name "search-subjects", value bioseq-list ' + subject[len("sequences"):] + " } }"
    info.setdefault("program-options", "{ }")
    names = [k for k in ("queries", "algorithm-options", "program-options", "format-options") if k in info]
    info = f'database {database}, program {info["program"]}, service {info["service"]}, created-by "x", ' + ", ".join(f"{k} {info[k]}" for k in names)
    binary(where, "Blast4-reply ::= { body get-request-info { " + info + " } }", "get-request-info.1")
    binary(where, 'Blast4-reply ::= { body get-search-info { request-id "TESTRID1", info ' + info_reply + " } }", "get-search-info.1")
    c.setup(where, text, request, lambda t, n: binary(where, t, n))


def run(where, c, side, port):
    out = f"{where}/{side}"
    os.makedirs(out)
    path = (TLS or (IG + "/bin" if c.program.startswith("ig") else NCBI)) if side == "ncbi" else OURS
    env = {"BLASTDB": "", "CONN_LBSMD_DISABLE": "1", "CONN_DISPD_DISABLE": "1", "CONN_LOCAL_ENABLE": "1", **c.env,
           "BLAST4_CONN_LOCAL_SERVER_1": f"HTTP 127.0.0.1:{port} /{os.path.basename(where)}/{side}/blast4.cgi"}
    if TLS:
        env = {**env, "CONN_DISPD_DISABLE": "0", "CONN_LOCAL_ENABLE": "0", "CONN_HOST": "localhost", "CONN_PORT": port, "SSL_CERT_FILE": WORK + "/tls/ca.pem",
               "CONN_HTTP_USER_HEADER": f"X-Case: {os.path.basename(where)}/{side}"}
        env.update(c.env)
    args = [a.replace("@OUT@", out).replace("@WHERE@", where) for a in c.args + c.remote]
    r = sh([path + "/" + c.program] + args, env)
    for name, data in ("stdout", r.stdout), ("stderr", r.stderr), ("status", str(r.returncode).encode()):
        with open(f"{out}/{name}", "wb") as f:
            f.write(data)


def files(where, side):
    r = {}
    for f in os.listdir(where):
        if f.startswith(side + "."):
            r[f[len(side):]] = open(f"{where}/{f}", "rb").read()
    for f in os.listdir(f"{where}/{side}"):
        r[f] = open(f"{where}/{side}/{f}", "rb").read()
    return r


def normal(name, data, side):
    if name.endswith((".get-sequences.req", ".get-sequence-parts.req")):
        # the ids are in the order of their addresses in memory
        head, _, items = asn.text(data).partition("seq-")
        return head, sorted(" ".join(x.split()).strip("{}, ") for x in items.partition("{")[2].split("},\n"))
    if name.endswith(".head"):
        # what differs on purpose or by the time
        data = re.sub(rb"/(ncbi|rust)\b", b"/SIDE", data)
        data = re.sub(rb"&platform=[^ &]*", b"&platform=X", data)
        data = re.sub(rb" T=\d+", b" T=X", data)
        data = re.sub(rb"(?m)^(User-Agent|Host|NCBI-PHID|NCBI-SID|X-[^:]*ID):.*\n", rb"\1\n", data)
    if name in ("stderr", "stdout"):
        data = data.replace(NCBI.encode() + b"/", b"")
        # places in the source, and the names of functions
        data = re.sub(rb'T0 "[^"]*", line \d+: ', b"T0 ", data)
        data = re.sub(rb"(Exception::\w+\)) \S*(?:::\S*)?\(\) - ", rb"\1 - ", data)
        data = data.replace(b"/%s/" % side.encode(), b"/SIDE/")
        data = re.sub(rb"&platform=[^ &\]):]*", b"&platform=X", data)
        data = re.sub(rb"WORKER: T\d+", b"WORKER: T", data)
        # the same in an archive, where lines are broken
        data = re.sub(rb'"Error: NCBI C\+\+[^:]*: T0 .*?NULL\s+pointer."', lambda m: b"" if b"ThrowNull" in m[0] or b"ncbiobj.rs" in re.sub(rb"\s", b"", m[0]) else m[0], data, flags=re.S)
    return data


def one(i, c, port):
    where = f"{WORK}/{'tls' if TLS else 'case'}{i}"
    subprocess.run(["rm", "-rf", where])
    try:
        prepare(where, c)
        run(where, c, "ncbi", port)
        run(where, c, "rust", port)
    except Exception as e:
        return f"case{i} {c}: {type(e).__name__}: {str(e)[:200]}"
    a, b = files(where, "ncbi"), files(where, "rust")
    bad = [f for f in sorted(a.keys() | b.keys()) if f not in a or f not in b or normal(f, a[f], "ncbi") != normal(f, b[f], "rust")]
    return f"case{i} {c}: DIFFERENT {' '.join(bad)}" if bad else None


if __name__ == "__main__":
    os.makedirs(WORK + "/home", exist_ok=True)
    cases.databases(WORK, lambda cmd: sh([NCBI + "/" + cmd[0]] + cmd[1:]))
    server = subprocess.Popen([sys.executable, "-I", HERE + "/server.py", WORK, NCBI], stdout=subprocess.PIPE, stdin=subprocess.DEVNULL)
    port, tls_port = server.stdout.readline().decode().split()
    try:
        all_cases = cases.DISPATCHER if TLS else cases.CASES
        if DELTA:
            all_cases = all_cases + cases.more(WORK, lambda cmd: sh([NCBI + "/" + cmd[0]] + cmd[1:]), DELTA, IG)
        todo = [(i, c) for i, c in enumerate(all_cases) if FILTER in f"case{i} {c}"]
        with ThreadPoolExecutor(int(os.environ.get("J", "24"))) as pool:
            bad = [r for r in pool.map(lambda ic: one(*ic, tls_port if TLS else port), todo) if r]
    finally:
        server.kill()
    print(*bad, sep="\n")
    # so that a run in which nothing reached the server doesn't look like a success
    where = [f"{WORK}/{'tls' if TLS else 'case'}{i}" for i, _ in todo]
    codes = collections.Counter(open(w + "/ncbi/status").read().strip() for w in where)
    reached = sum(any(n.startswith("ncbi.") and n.endswith(".head") for n in os.listdir(w)) for w in where)
    print(f"{len(bad)} of {len(todo)} cases are different; NCBI's exit codes {dict(codes)}; {reached} cases with requests")
