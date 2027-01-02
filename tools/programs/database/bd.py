"""usage: bd.py O REPO SET[,SET] [filter]: compares programs of app/blastdb and the maskers with NCBI's: messages, exit code, all files made. Each case runs in its own copy of bd/db."""
import sys,os,subprocess,tempfile,shutil,re,concurrent.futures as cf,time,shlex,json,importlib.util
import importlib.util as iu; sp_=iu.spec_from_file_location('semaphores',os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/semaphores.py'); sem=iu.module_from_spec(sp_); sp_.loader.exec_module(sem)
sp_=iu.spec_from_file_location('lmdb_file',os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/lmdb_file.py'); lmdb_file=iu.module_from_spec(sp_); sp_.loader.exec_module(lmdb_file)
O,repo,sets=sys.argv[1:4]; P=os.environ.get('P','quick'); filt=sys.argv[4] if len(sys.argv)>4 else ''
NB=os.environ.get('N',O+'/ncbi-bin/ncbi-blast-2.17.0+/bin/'); RB=os.environ.get('R',repo+'/target/'+P+'/'); D=O+'/bd/db'
sp=importlib.util.spec_from_file_location('cases',os.path.dirname(os.path.abspath(__file__))+'/cases.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
cs=[x for s in sets.split(',') for x in m.get(s,json.load(open(O+'/bd/ids.json')))]
# a case: (command, {files to make first: bytes}, writes files?)
import ctypes; LC=ctypes.CDLL(None)
LC.clonefile.argtypes=[ctypes.c_char_p,ctypes.c_char_p,ctypes.c_uint32]
def norm(t):
    t=re.sub(rb'(\(CSerialException::\w+\))(?:(?!\n\n|\n[A-Z]).)*',rb'\1',t,flags=re.S)
    t=re.sub(rb'\d\d/\d\d/\d\d \d\d:\d\d:\d\d T(\d+) "[^"\n]*\.(\w+)", line \d+: (\w+: (\([\w:.]+\) )?)([\w:~<>]+\([^\n()]*\)( const)? - )?',rb'LOG T\1 \3',t); t=re.sub(rb' in [\d.]+ (milli|micro|nano)?seconds?$',b' in X',t,flags=re.M)
    t=t.replace(b'libc++abi: ',b''); t=re.sub(rb', build \w+ \d+ \d+ [\d:]+',b'',t)
    t=re.sub(rb'"[^"\n]*\.(cpp|hpp|rs)", line \d+: (\w+: \([\w: ]+\))( ([\w:~<>]+\([^\n()]*\)( const)? )?-)?',rb'\2',t)
    t=re.sub(rb'in [\d.e-]+ seconds',b'in X seconds',t); return re.sub(rb'current time: [\d/: ]+',b'current time: X',t)
def fnorm(f,b):
    if lmdb_file.is_lmdb(b): return lmdb_file.stored(b)
    M=rb'(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)'; k=lambda m:b'D'*len(m[0])
    b=re.sub(M+rb' [\d ]?\d, \d{4}  [\d ]?\d:\d\d [AP]M',k,b); b=re.sub(rb'\d\d/\d\d/\d{4} \d\d:\d\d:\d\d',b'D',b); b=re.sub(M+rb' [\d ]?\d, \d{4} +\d\d:\d\d:\d\d',k,b)
    b=re.sub(M+rb' [\d ]?\d \d\d:\d\d:\d\d \d{4}',k,b)
    if f.endswith('-lock'): b=re.sub(rb'(/MDB[rw]).{12}',rb'\1',b,flags=re.S)
    b=re.sub(rb'"\d{4}-\d\d-\d\dT[\d:]{8}"',b'"D"',b)
    return norm(b) if b[:200].isascii() and b'\0' not in b[:200] else b
def snap(d):
    r={}
    for p,_,fs in os.walk(d):
        for f in fs:
            q=os.path.join(p,f); st=os.lstat(q); r[q[len(d)+1:]]=(st.st_ino,st.st_mtime_ns,st.st_size)
    return r
def one(b,cmd,files,wr,shared):
    a=shlex.split(cmd); env={}
    while '=' in a[0]: k,v=a.pop(0).split('=',1); env[k]=v
    if wr or files:
        top=tempfile.mkdtemp(dir=O+'/bd'); os.mkdir(top+'/x'); d=top+'/x/db'; assert LC.clonefile(D.encode(),d.encode(),0)==0
        for k,v in files.items(): open(d+'/'+k,'wb').write(v)
    else: top=None; d=shared
    d=os.path.realpath(d)
    old=snap(d) if wr else {}; t=time.time()
    try:
        try: r=subprocess.run(['/usr/bin/sandbox-exec','-p','(version 1)(allow default)(deny network*)']+[b+a[0]]+a[1:],cwd=d,env=dict({'PATH':'/usr/bin:/bin','HOME':d},**env),capture_output=True,stdin=open(d+'/stdin','rb') if 'stdin' in files else subprocess.DEVNULL,timeout=60)
        except subprocess.TimeoutExpired: return('TIMEOUT',b'',b'',{},60)
        except FileNotFoundError: print('no program',b+a[0],flush=True); os._exit(1)
        t=time.time()-t; fs={}
        if wr:
            new=snap(d); fs={f:fnorm(f,open(d+'/'+f,'rb').read()) for f in new if new[f]!=old.get(f)}
            for f in old:
                if f not in new: fs[f]=b'(deleted)'
        z=lambda x:norm(x).replace(b.encode(),b'').replace(d.encode(),b'CWD')
        return(r.returncode,z(r.stdout),z(r.stderr),{k:v.replace(d.encode(),b'CWD') for k,v in fs.items()},t)
    finally:
        if top: sem.rmtree(top)
def run(c):
    cmd,files,wr=c; x=one(NB,cmd,files,wr,D); y=one(RB,cmd,files,wr,D); o=[]; k=[]
    for i,n in enumerate(['exit','stdout','stderr']):
        if x[i]!=y[i]:
            p,q=x[i],y[i]
            if i:
                p,q=p.split(b'\n'),q.split(b'\n'); l=next((j for j,(u,v) in enumerate(zip(p,q)) if u!=v),min(len(p),len(q))-1); n+=' line %d'%l; p=b'\n'.join(p[l:l+3]); q=b'\n'.join(q[l:l+3])
            k.append(n.split()[0]); o.append('  %s:\n    ncbi %s\n    ours %s'%(n,str(p)[:400],str(q)[:400]))
    for f in sorted(set(x[3])|set(y[3])):
        p,q=x[3].get(f),y[3].get(f)
        if p!=q:
            j=None if p is None or q is None else next((i for i in range(min(len(p),len(q))) if p[i]!=q[i]),min(len(p),len(q)))
            k.append(f.split('.')[-1]); o.append('  file %s: %s %s first difference %s %s'%(f,None if p is None else len(p),None if q is None else len(q),j,'' if j is None else (p[max(0,j-10):j+30],q[max(0,j-10):j+30])))
    return cmd+" "+str({k:v[:60] for k,v in files.items() if k in("l","stdin")}),o,x[4],y[4],len(x[3]),x[0],'exit %s: '%x[0]+' '.join(k),len(x[1])
cs=[x if isinstance(x,tuple) else (x,{},False) for x in cs]; cs=[x for x in cs if filt in x[0]]
part=os.environ.get('PART')
if part: import random; a_,b_=map(int,part.split('/')); random.Random(3).shuffle(cs); cs=cs[a_::b_]
bad=nf=nb=0; ta=tb=0; codes={}; kinds={}; t0=time.time()
with cf.ThreadPoolExecutor(int(os.environ.get('J','14'))) as ex:
    for a,o,s,t,n,c_,k,b in ex.map(run,cs):
        ta+=s; tb+=t; nf+=n; nb+=b; codes[c_]=codes.get(c_,0)+1
        if o:
            bad+=1; kinds.setdefault(k,[]).append(a)
            if bad<=int(os.environ.get('MAX','15')): print('DIFF',a[:400]); print('\n'.join(o))
for k,v in sorted(kinds.items(),key=lambda x:-len(x[1]))[:int(os.environ.get('K','25'))]: print(len(v),'x [%s] e.g. %s'%(k,' | '.join(x[:150] for x in v[:3])))
print(len(cs),'cases',bad,'differ;',nf,'files,',nb,'bytes of output; exit codes',codes,'time ncbi %.0f ours %.0f, all %.0f'%(ta,tb,time.time()-t0))
