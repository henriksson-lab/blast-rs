"""usage: damage.py WORK REPO ARCHIVE N [cut|edit|id] [COMMAND]: cuts an archive at N places, changes a few characters, or renames sequences so that they can't be found, and compares blast_formatter of both.
COMMAND is for other files than archives, such as "psiblast -in_pssm FILE -db prog/pdb"; paths are relative to WORK."""
import sys,subprocess,random,os,tempfile,concurrent.futures as cf,collections,re
O,repo,f,n=sys.argv[1:5]; mode=(sys.argv+['cut'])[5]; cmd=sys.argv[6].split() if len(sys.argv)>6 else None; d=open(f,'rb').read(); r=random.Random(3)
B=[__import__('os').environ.get('N',O+'/ncbi-bin/ncbi-blast-2.17.0+/bin/'),repo+'/target/quick/']
FMT=['0','1','2','3','4','5','6','7','8','9','10','11','12','13','14','15','16','17','18','0 -html','3 -html','0 -num_descriptions 3 -num_alignments 0','0 -sorthits 2','0 -show_gis -parse_deflines']
COL='qseqid qgi qacc qaccver qlen sseqid sallseqid sgi sallgi sacc saccver sallacc slen qstart qend sstart send qseq sseq evalue bitscore score length pident nident mismatch positive gapopen gaps ppos frames qframe sframe btop staxid ssciname scomname sblastname sskingdom staxids sscinames stitle salltitles sstrand qcovs qcovhsp qcovus'.split()
def fmt(k):
    if mode!='id': return ['6']
    q=random.Random(k); f=q.choice(FMT+['c']*20)
    return f.split() if f!='c' else [q.choice(['6 ','7 ','10 '])+' '.join(q.sample(COL,q.choice([1,1,2,3,6])))]
def edit(k):
    if mode=='id':
        q=random.Random(k); a=d.index(b'alignments'); m=list(re.finditer(rb'(local str|accession|db|name|id) ("[^"]*"|\d+)',d[a:])); m=[x for x in m if x.group(2)[:4] not in (b'"num',b'"sum',b'"com',b'"hsp',b'"bit',b'"e_v',b'"sco',b'"bla',b'"seq_')]
        x=q.choice(m); n=q.choice([b'"nosuch"',b'"X99999"',b'"12"']) if x.group(2)[:1]==b'"' else b'7'
        if q.random()<.6: return d[:a]+d[a:].replace(x.group(0),x.group(1)+b' '+n)
        return d[:a+x.start(2)]+n+d[a+x.end(2):]
    q=random.Random(k); w=q.randrange(6); n=q.choice([1,1,2,5,30])
    if w==0: return d[:k]+d[k+n:]
    if w==1: return d[:k]+d[k:k+n]*2+d[k+n:]
    if w==2: return d[:k]+bytes([q.choice(b'{},"-0 9aZ\n\'')])+d[k+1:]
    if w==3: return d[:k]+bytes([q.randrange(256)])+d[k:]
    # a whole word or number
    m=[x for x in re.finditer(rb'[\w-]+',d[k:k+200])]
    if not m: return d[:k]
    a,b=m[-1].span(); x=m[-1].group()
    y=q.choice([b'-1',b'0',b'99999999999',b'2147483648',b'']) if x[-1:].isdigit() else q.choice([b'x',b'',x+x,b'TRUE'])
    return d[:k+a]+y+d[k+b:]
def norm(t): t=re.sub(rb'\S*/tmp\w+/a\.asn',b'FILE',t); return re.sub(rb"\n    T0 [^\n]*(Frame type=|invalid enum value)[^\n]*",b"",re.sub(rb'"[^"\n]*\.(cpp|hpp|rs)", line \d+: (\w+: \([\w: ]+\))( ((\w+::)*ncbi::[^\n]*?\(\) )?-)?',rb'\2',t))
def one(k):
    with tempfile.TemporaryDirectory(dir=O) as t:
        open(t+'/a.asn','wb').write(d[:k] if mode=='cut' else edit(k)); o=[]
        for b in B:
            try: p=subprocess.run(['/usr/bin/sandbox-exec','-p','(version 1)(allow default)(deny network*)',*([b+cmd[0]]+[t+'/a.asn' if x=='FILE' else x for x in cmd[1:]] if cmd else [b+'blast_formatter','-archive',t+'/a.asn','-outfmt']+fmt(k))],capture_output=True,cwd=O if cmd else t,timeout=8)
            except subprocess.TimeoutExpired: o.append('TIMEOUT'); continue
            o.append((p.returncode,p.stdout.replace(b.encode(),b''),norm(b"\n".join(l for l in p.stderr.replace(b.encode(),b'').splitlines() if b"pre-fetching" not in l and b"[URL_Connect" not in l and b"[ID2]" not in l and b"genbank" not in l and b"NCBI_SERVER" not in l and b"SOCK" not in l and b"CONN" not in l and b"[LBSM" not in l and b"LBSMD" not in l and b"offset=0x" not in l and b"Stack trace" not in l))))
        return k,o
bad=0; K=collections.Counter()
with cf.ThreadPoolExecutor(14) as ex:
    for k,o in ex.map(one,sorted(r.sample(range(len(d)),int(n)))):
        if o[0]=='TIMEOUT': K['skipped: NCBI waits for the network']+=1; continue
        K[o[0][0]]+=1
        if o[0]!=o[1]:
            bad+=1
            if bad<12: print(k,fmt(k) if mode=='id' else str(edit(k)[max(0,k-20):k+30]) if mode=='edit' else '',d[max(0,k-25):k],[(x[0],len(x[1]),x[2][:200]) if x!='TIMEOUT' else x for x in o])
print(n,mode,'cases',bad,'differ',K)
