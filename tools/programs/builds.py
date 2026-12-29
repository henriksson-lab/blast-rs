"""usage: builds.py WORK BINARY...: cycles of several builds of blast-rs on the cases of speed.py, relative to the first. env: K runs of each (3), J at the same time (4), F filter (regular expression)"""
import sys,os,re,concurrent.futures as cf
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
W=sys.argv[1]; B=[os.path.realpath(b) for b in sys.argv[2:]]; sys.argv=[sys.argv[0],W,'.']; import speed
K=int(os.environ.get('K',3)); F=os.environ.get('F','')
def one(n):
    r={b:[] for b in B}
    for i in range(K):
        for b in B[::1 if i%2 else -1]: r[b].append(run(n,b))
    return n,[min(v[0] for v in r[b]) for b in B],[r[b][0][3] for b in B]
def run(n,b):
    speed_b=b; a=speed.C[n]; import subprocess,tempfile,hashlib
    with tempfile.TemporaryDirectory(dir=speed.D) as t:
        out=open(t+'/out','w+b'); e=subprocess.run(['/usr/bin/time','-l',b,*a.replace('OUT',t+'/x').split()],cwd=speed.D,stdout=out,stderr=subprocess.PIPE).stderr.decode()
        out.seek(0); g=lambda x: int(re.search(r'(\d+)\s+'+x,e).group(1)); return g('cycles elapsed'),0,0,hashlib.md5(out.read()).hexdigest()
with cf.ThreadPoolExecutor(int(os.environ.get('J',4))) as ex:
    for n,c,h in ex.map(one,[n for n in speed.C if re.search(F,n)]): print('%-22s %7.2f Gc '%(n,c[0]/1e9),*['%6.3f'%(x/c[0]) for x in c[1:]],'' if len(set(h))==1 else 'output differs',flush=True)
