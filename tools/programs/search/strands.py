# rpstblastn with one strand of the query, whose length the original halves: NCBI's program against ours.
# strands.py <folder with prog/qnr.fa and prog/rps> <NCBI bin> <blast-rs>
import subprocess,random,sys,os,concurrent.futures as cf
O,N,U=sys.argv[1:4]; g=random.Random(int(os.environ.get("SEED","5"))); W=O+'/st'; os.makedirs(W,exist_ok=True)
s={}; 
for l in open(O+'/prog/qnr.fa'):
    if l[0]=='>': k=l[1:].split()[0]; s[k]=''
    else: s[k]+=l.strip()
rc=lambda x:x[::-1].translate(str.maketrans('ACGTacgt','TGCAtgca'))
jobs=[]
for i in range(80):
    f=f'{W}/q{i}.fa'
    with open(f,'w') as o:
        for j in range(g.randint(1,4)):
            t=''.join(g.choice('ACGT') for _ in range(g.randint(0,300)))+g.choice(list(s.values()))+''.join(g.choice('ACGT') for _ in range(g.randint(0,300)))
            t=''.join(g.choice('ACGT') if g.random()<.03 else c for c in t)
            if g.random()<.5: t=rc(t)
            o.write(f'>q{j}\n{t}\n')
    for st in ('plus','minus','both'):
        for x in ([],['-comp_based_stats','F'],['-seg','yes','-evalue','1000']): jobs.append(['-query',f,'-db',O+'/prog/rps','-strand',st]+x)
def run(a): return [(lambda r:(r.returncode,r.stdout,r.stderr))(subprocess.run(p+a,capture_output=True,stdin=subprocess.DEVNULL)) for p in ([N+'/rpstblastn'],[U,'rpstblastn'])]
bad=0; b=0
with cf.ThreadPoolExecutor(8) as e:
    for a,(n,u) in zip(jobs,e.map(run,jobs)):
        b+=len(n[1])
        if n!=u: bad+=1; print('DIFF',' '.join(a),n[0],u[0],u[2][-300:])
print(len(jobs),'cases',bad,'differ',b,'bytes')
