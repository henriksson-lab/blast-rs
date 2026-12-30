"""Values of the module NCBI-Blast4 from binary ASN.1 to text and back, with NCBI's datatool."""
import os, subprocess, tempfile

OBJECTS = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + "/../../../reference/src/ncbi-blast-2.17.0+-src/c++/src/objects")
DIRS = "general seqloc seqalign seq seqset scoremat pub biblio medline seqfeat seqblock seqres seqcode"
MODULES = " ".join(sorted(f"{OBJECTS}/{d}/{f}" for d in DIRS.split() for f in os.listdir(f"{OBJECTS}/{d}") if f.endswith(".asn") and "_ref" not in f))
NCBI = None  # the directory with datatool and blastdbcmd


def datatool(args, data, suffix):
    with tempfile.TemporaryDirectory() as d:
        with open(d + "/in", "wb") as f:
            f.write(data)
        cmd = [NCBI + "/datatool", "-m", OBJECTS + "/blast/blast.asn", "-M", MODULES] + [a.replace("@", d) for a in args]
        r = subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True)
        if r.returncode:
            raise Exception(r.stderr.decode()[:500])
        return open(d + "/out", "rb").read()


def binary(text):
    return datatool(["-v", "@/in", "-e", "@/out"], text.encode("latin-1"), "")


def text(data, kind="Blast4-request"):
    return datatool(["-t", kind, "-d", "@/in", "-p", "@/out"], data, "").decode("latin-1")
