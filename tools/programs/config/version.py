"""Compares what the programs print of their versions, and the files that programs on macOS take their arguments from."""
import re, subprocess, sys, os, shutil
N, S, O = map(os.path.abspath, sys.argv[1:4])  # directory of NCBI's programs, our blast-rs, a directory for files
N += "/"
bad = n = 0
def norm(t):
    t = re.sub(rb", build .*|[A-Z][a-z]{2} [ \d]\d \d{4} \d\d:\d\d:\d\d", b"", t)
    t = re.sub(rb" (Build-Date|GitBranch|Revision):.*\n|<(gitbranch|revision)>.*\n| date=\"\"", b"", t)
    t = re.sub(rb'"(date|gitbranch|revision)": "[^"]*", ', b"", t)
    return re.sub(rb"Clang_[-\w.]*|rustc-Release[-\w]*", b"SIG", t)
SB = ["/usr/bin/sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]
E = {"PATH": "/usr/bin:/bin", "HOME": O, "BLAST_USAGE_REPORT": "false", "NCBI_DONT_USE_NCBIRC": "1"}
for p in sorted(os.listdir(N)):
    if subprocess.run([S, p, "-version"], capture_output=True, env=E).returncode: continue
    for a in ["-version"], ["-version-full"], ["-version-full-xml"], ["-version-full-json"], ["-xmlhelp"], ["-version", "-x"], ["-x", "-version-full-xml"], ["-version-full-xm"]:
        r = [subprocess.run(SB + c + a, env=E, capture_output=True, stdin=subprocess.DEVNULL) for c in ([N + p], [S, p])]
        n += 1; k = [(x.returncode, norm(x.stdout), norm(x.stderr)) for x in r]
        if k[0] != k[1]: bad += 1; print("== DIFFERENT", p, a, k[0][0], k[1][0], *(x[1][:700].decode() + x[2][-300:].decode() for x in k), sep="\n") if bad < 5 else print(p, a)
print(bad, "of", n)
# the file of arguments
D = O + "/argt"; shutil.rmtree(D, ignore_errors=True); os.makedirs(D)
shutil.copy(N + "blastdbcmd", D + "/blastdbcmd"); shutil.copy(S, D + "/blast-rs")
for t in "-version", "-db\n  " + O + "/config/db1/x -entry\tall", "-version-full-json junk", "", "   \n", "-db 'x y' -info":
    open(D + "/blastdbcmd.args", "w").write(t)
    for more in [], ["-psn_0_1"], ["-psn_0_1", "x"], ["-info"]:
        r = [subprocess.run(SB + c + more, env=E, capture_output=True, stdin=subprocess.DEVNULL) for c in ([D + "/blastdbcmd"], [D + "/blast-rs", "blastdbcmd"])]
        k = [(x.returncode, norm(x.stdout), re.sub(rb'"[^"]*", line \d+: ', b"", x.stderr)) for x in r]
        print("args", repr(t[:20]), more, "same" if k[0] == k[1] else k)
