"""Compares how NCBI's programs and ours read configuration files: what is found shows in where a database is looked for."""
import os, re, subprocess, sys, shutil
NCBI, OURS, W = map(os.path.abspath, sys.argv[1:4])  # directory of NCBI's programs, our blast-rs, a directory for files
D = W + "/config"; shutil.rmtree(D, ignore_errors=True); os.makedirs(D + "/dir"); os.makedirs(D + "/home"); os.makedirs(D + "/prog")
for i in range(6): os.makedirs(f"{D}/db{i}")
for i in range(6):
    open(f"{D}/db{i}/in.fa", "w").write(f">s{i} title of {i}\nMKVLAAGIVGLLLAQWERTY{'ACDEFGHIK'*(i+1)}\n")
    subprocess.run([NCBI + "/makeblastdb", "-in", f"{D}/db{i}/in.fa", "-dbtype", "prot", "-out", f"{D}/db{i}/x"], capture_output=True, env={"BLAST_USAGE_REPORT": "false", "NCBI_DONT_USE_NCBIRC": "1"})
db = lambda i, more="": f"[BLAST]\nBLASTDB={D}/db{i}\n{more}"
inh = lambda s: f"[NCBI]\n.Inherits={s}\n"
C = {}
P = "blastdbcmd"
def case(name, files, env={}, args=()): C[name] = (files, env, args)
case("plain", {".ncbirc": db(0)})
case("none", {})
case("utf8 bom", {".ncbirc": b"\xef\xbb\xbf" + db(0).encode()})
case("utf16", {".ncbirc": db(0).encode("utf-16")})
case("utf16be", {".ncbirc": b"\xfe\xff" + db(0).encode("utf-16-be")})
case("half bom", {".ncbirc": b"\xef\xbb" + db(0).encode()})
case("half bom2", {".ncbirc": b"\xff" + db(0).encode()})
case("inherits", {".ncbirc": inh("a"), "a.ini": db(1)})
case("inherits own first", {".ncbirc": inh("a") + db(0), "a.ini": db(1)})
case("inherits ini", {".ncbirc": inh("a.ini"), "a.ini": db(1)})
case("inherits as is", {".ncbirc": inh("a.txt"), "a.txt": db(1)})
case("inherits as is2", {".ncbirc": inh("a.txt"), "a.ini": db(2), "a.txt": db(1)})
case("two", {".ncbirc": inh("a, b"), "a.ini": db(1), "b.ini": db(2)})
case("two reversed", {".ncbirc": inh("b a"), "a.ini": db(1), "b.ini": db(2)})
case("two lines", {".ncbirc": inh("a") + ".Inherits=b\n", "a.ini": db(1), "b.ini": db(2)})
case("two lines empty", {".ncbirc": inh("") + ".Inherits=b\n", "b.ini": db(2)})
case("absent", {".ncbirc": inh("a b") + db(0), "b.ini": db(2)})
case("nested", {".ncbirc": inh("a"), "a.ini": inh("b"), "b.ini": db(2)})
case("nested absent", {".ncbirc": inh("a"), "a.ini": inh("b c"), "b.ini": db(2)})
case("in directory", {".ncbirc": inh("dir/a"), "dir/a.ini": inh("b"), "dir/b.ini": db(2), "b.ini": db(3)})
case("home", {"home/.ncbirc": inh("a"), "a.ini": db(1), "home/a.ini": db(2)})
case("empty value hides", {".ncbirc": inh("a") + "[BLAST]\nBLASTDB=\n", "a.ini": db(1)})
case("quoted", {".ncbirc": inh("'a b'"), "a b.ini": db(1)})
case("unbalanced", {".ncbirc": inh("'a b"), "a.ini": db(1)})
case("bad base", {".ncbirc": inh("a") + db(0), "a.ini": "[BLAST\n"})
case("bad ncbirc", {".ncbirc": "[BLAST\n"})
case("bad later", {".ncbirc": db(0) + "[X\n"})
case("bad later in base", {".ncbirc": inh("a"), "a.ini": db(0) + "[X\n"})
case("bad later in program", {P + ".ini": db(0) + "[X\n"})
case("duplicate", {".ncbirc": db(0) + f"BLASTDB={D}/db1\n"})
case("duplicate empty", {".ncbirc": "[BLAST]\nBLASTDB=\n" + f"BLASTDB={D}/db1\n"})
case("overrides", {".ncbirc": db(0), "o.txt": db(1)}, {"NCBI_CONFIG_OVERRIDES": "o.txt"})
case("overrides path", {".ncbirc": db(0), "dir/o": db(1)}, {"NCBI_CONFIG_OVERRIDES": D + "/dir/o"})
case("overrides relative", {".ncbirc": db(0), "dir/o": db(1)}, {"NCBI_CONFIG_OVERRIDES": "dir/o"})
case("overrides absent", {".ncbirc": db(0)}, {"NCBI_CONFIG_OVERRIDES": "o.txt"})
case("overrides empty", {".ncbirc": db(0)}, {"NCBI_CONFIG_OVERRIDES": ""})
case("overrides inherits", {".ncbirc": db(0), "o": inh("a"), "a.ini": db(1)}, {"NCBI_CONFIG_OVERRIDES": "o"})
case("overrides bad", {".ncbirc": db(0), "o": "[x\n"}, {"NCBI_CONFIG_OVERRIDES": "o"})
case("overrides and environment", {"o": db(1)}, {"NCBI_CONFIG_OVERRIDES": "o", "NCBI_CONFIG__BLAST__BLASTDB": D + "/db2"})
case("environment", {".ncbirc": db(0)}, {"NCBI_CONFIG__BLAST__BLASTDB": D + "/db2"})
case("environment inherits", {".ncbirc": db(0), "a.ini": db(1)}, {"NCBI_CONFIG_Inherits__NCBI": "a"})
case("program", {".ncbirc": db(0), P + ".ini": db(1)})
case("program inherits", {".ncbirc": db(0), P + ".ini": inh("a"), "a.ini": db(2)})
case("program absent base", {".ncbirc": inh("z"), P + ".ini": inh("a b"), "a.ini": db(2)})
case("program and ncbirc inherit", {".ncbirc": inh("a") + db(0), P + ".ini": "[X]\ny=1\n", "a.ini": db(2)})
case("program and ncbirc inherit nested", {".ncbirc": inh("a"), P + ".ini": inh("c"), "a.ini": inh("b"), "b.ini": db(2), "c.ini": inh("d")})
case("program bad base", {P + ".ini": inh("a"), "a.ini": "[x\n"})
case("program bad", {P + ".ini": "x\n"})
case("no ncbirc in program", {".ncbirc": db(0), P + ".ini": "[NCBI]\nDONT_USE_NCBIRC=1\n"})
case("no ncbirc in base", {".ncbirc": db(0), P + ".ini": inh("a"), "a.ini": "[NCBI]\nDONT_USE_NCBIRC=1\n"})
case("no ncbirc in overrides", {".ncbirc": db(0), "o": "[NCBI]\nDONT_USE_NCBIRC=1\n"}, {"NCBI_CONFIG_OVERRIDES": "o"})
case("config path", {"dir/.ncbirc": db(3), ".ncbirc": db(0)}, {"NCBI_CONFIG_PATH": "dir"})
case("config path and rest", {".ncbirc": db(0)}, {"NCBI_CONFIG_PATH": "dir::"})
case("NCBI", {"dir/.ncbirc": db(3)}, {"NCBI": D + "/dir"})
case("not local", {".ncbirc": db(0), "dir/.ncbirc": db(3)}, {"NCBI": D + "/dir", "NCBI_DONT_USE_LOCAL_CONFIG": "1"})
case("beside program", {"prog/.ncbirc": db(4)}, {"@": "1"})
case("beside program with overrides", {"prog/.ncbirc": db(4), "o": "[X]\ny=1\n"}, {"@": "1", "NCBI_CONFIG_OVERRIDES": "o"})
case("conffile", {".ncbirc": db(0), "c.txt": inh("a"), "a.ini": db(2)}, {}, ["-conffile", "c.txt"])
case("itself", {".ncbirc": inh("a"), "a.ini": inh("a") + db(1)})
keep = {"db%d" % i for i in range(6)}
def norm(b): return re.sub(rb'"[^"]*", line \d+: ', b"", re.sub(rb"T\d+ ", b"", b.replace(b"ncbi::IRWRegistry::x_Read() ", b""))).replace(NCBI.encode(), b"").replace(OURS.encode(), b"")
bad = 0
for name, (files, env, args) in C.items():
    outs = []
    for bin in NCBI, OURS:
        for f in os.listdir(D):
            if f in keep: continue
            shutil.rmtree(D + "/" + f) if os.path.isdir(D + "/" + f) and not os.path.islink(D + "/" + f) else os.unlink(D + "/" + f)
        for x in "dir", "home", "prog": os.makedirs(D + "/" + x)
        for f, text in files.items(): open(D + "/" + f, "wb").write(text if isinstance(text, bytes) else text.encode())
        e = {"PATH": "/usr/bin:/bin", "HOME": D + "/home", "BLAST_USAGE_REPORT": "false", **env}
        exe = [NCBI + "/" + P] if bin == NCBI else [OURS, P]
        if e.pop("@", None):
            if bin == NCBI: shutil.copy(exe[0], D + "/prog/" + P)
            else:
                shutil.copy(OURS, D + "/prog/blast-rs")
            exe = [D + "/prog/" + P] if bin == NCBI else [D + "/prog/blast-rs", P]
        cmd = ["/usr/bin/sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]
        try:
            r = subprocess.run(cmd + exe + list(args) + ["-db", "x", "-entry", "all", "-outfmt", "%a %t"], env=e, cwd=D, stdin=subprocess.DEVNULL, capture_output=True, timeout=30)
            outs.append((r.returncode, r.stdout, norm(r.stderr)))
        except subprocess.TimeoutExpired: outs.append(("timeout", b"", b""))
    if outs[0] != outs[1]:
        bad += 1
        print("== DIFFERENT", name); [print("  ", o[0], o[1][:80], o[2][:500].decode(errors="replace")) for o in outs]
print(bad, "of", len(C), "different")
