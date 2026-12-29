"""cmp.py O repo set [seed-filter]: runs NCBI's program and ours with the same arguments and compares all output"""
import re,zlib,sys,subprocess,os,tempfile,shutil,difflib,concurrent.futures as cf,importlib.util
O,repo,which=sys.argv[1:4]; filt=sys.argv[4] if len(sys.argv)>4 else ''
N=os.environ.get('N',O+'/ncbi-bin/ncbi-blast-2.17.0+/bin/'); R=repo+'/target/'+os.environ.get('P','quick')+'/'; D=O+'/prog/'
sp=importlib.util.spec_from_file_location('cases',os.path.dirname(os.path.abspath(__file__))+'/cases.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
def gz(t): # the content of compressed data; one that has no end is marked
    if t[:2]!=b'\x1f\x8b': return t
    z=zlib.decompressobj(31); x=z.decompress(t); return b'gzip\n'+x+(b'' if z.eof else b'NO END')
def one(d,b,prog,args,env,inp):
    w=d+'/w'; shutil.rmtree(w,ignore_errors=True); os.mkdir(w)
    e={'PATH':'/usr/bin:/bin','HOME':d,'TMPDIR':d}; e.update(env)
    try: r=subprocess.run(['/usr/bin/sandbox-exec','-p','(version 1)(allow default)(deny network*)']+[b+prog]+args,cwd=w,env=e,capture_output=True,timeout=int(os.environ.get('LIMIT','15')),stdin=open(inp) if inp else subprocess.DEVNULL)
    except subprocess.TimeoutExpired: return ('TIMEOUT',b'',b'',{})
    norm=lambda t: re.sub(rb'"[^"\n]*\.(cpp|hpp|rs)", line \d+: (\w+: \([\w: ]+\))( ((\w+::)*ncbi::[^\n]*?\(\) )?-)?',rb'\2',re.sub(rb', build \w+ \d+ \d+ [\d:]+',b'',t))
    r.stdout=gz(r.stdout)
    return (r.returncode,norm(r.stdout.replace(b.encode(),b'')),norm(r.stderr.replace(b.encode(),b'')),{f:gz(open(w+'/'+f,'rb').read()).replace(b.encode(),b'') for f in sorted(os.listdir(w))})
def run(c):
    prog,args=c[0],c[1].replace('@',D).split('~') if '~' in c[1] else c[1].replace('@',D).split()
    env=c[2] if len(c)>2 else {}; inp=c[3].replace('@',D) if len(c)>3 else None
    d=tempfile.mkdtemp(dir=D)
    try: a=one(d,N,prog,args,env,inp); b=one(d,R,prog,args,env,inp)
    finally: shutil.rmtree(d)
    if a==b or all(isinstance(x[0],int) and x[0]<0 for x in(a,b)): return c,None,a # crash: how much was written doesn't matter
    o=[]
    for name,x,y in [('exit',str(a[0]).encode(),str(b[0]).encode()),('stdout',a[1],b[1]),('stderr',a[2],b[2])]+[('file '+f,a[3].get(f,b'(none)'),b[3].get(f,b'(none)')) for f in sorted(set(a[3])|set(b[3]))]:
        if x!=y:
            l=[t[:170] for t in difflib.unified_diff(x.decode('latin1').splitlines(),y.decode('latin1').splitlines(),'ncbi','ours',lineterm='',n=0)]
            o.append(' '+name+':'); o+=['   '+t for t in l[2:14]]
    return c,o,a
cs=[c for c in m.cases(which) if filt in ' '.join(c[:2])]
bad=0; codes={}
with cf.ThreadPoolExecutor(int(os.environ.get("J","12"))) as ex:
    for c,o,a in ex.map(run,cs):
        codes[a[0]]=codes.get(a[0],0)+1
        if o:
            bad+=1
            if bad<=int(os.environ.get('MAX','8')): print('DIFF',c[0],c[1],*c[2:]); print('\n'.join(o))
print(len(cs),'cases,',bad,'differ; NCBI exit codes',codes)
