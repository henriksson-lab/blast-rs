"""usage: mask.py O REPO: makes $O/bd/db/wm: genomes with repeats, id lists and count files (by NCBI's windowmasker) for the sets dust, seg and win"""
import sys,os,random,subprocess
O,repo=sys.argv[1:3]; N=O+'/ncbi-bin/ncbi-blast-2.17.0+/bin/'; D=O+'/bd/db/wm/'; os.makedirs(D,exist_ok=True); r=random.Random(9)
rs=lambda n,a='ACGT':''.join(r.choices(a,k=n)); rc=lambda s:s[::-1].translate(str.maketrans('ACGTacgt','TGCAtgca'))
def mut(s,p): return ''.join(r.choice('ACGT') if r.random()<p else c for c in s)
def low(n): u=rs(r.randint(1,5)); return mut((u*(n//len(u)+1))[:n],.05)
def genome(n,fams,amb):
    L=[rs(r.randint(40,900)) for _ in range(fams)]; s=''
    while len(s)<n:
        k=r.random()
        if k<.45: s+=rs(r.randint(10,1500))
        elif k<.8: x=mut(r.choice(L),r.choice([0,.02,.1])); s+=x if r.random()<.5 else rc(x)
        elif k<.93: s+=low(r.randint(10,300))
        elif amb: s+=r.choice(['N'*r.randint(1,200),rs(r.randint(1,9),'NRYKMSWBDHV'),'N'])
    if amb: s=''.join(c.lower() if r.random()<.1 else c for c in s) if r.random()<.5 else s
    return s
def wrap(s,w): return '\n'.join(s[i:i+w] for i in range(0,len(s),w))
G=[(3000,2,0,1),(20000,4,1,3),(60000,5,1,5),(150000,8,1,4),(300000,10,1,2),(900,1,1,6)]
ids=['lcl|seq%d','gi|%d|ref|NC_00000%d.1| chr','chr%d some title','gnl|X|c%d','NC_00000%d.2','%d']
for g,(n,f,a,k) in enumerate(G):
    t=''
    for i in range(k):
        h=r.choice(ids); t+='>'+(h%((i+1,)*h.count('%d')))+'\n'+wrap(genome(r.randint(n//(2*k),n//k+n//k//2),f,a),r.choice([60,80,1000]))+'\n'
    open(D+'g%d.fa'%g,'w').write(t)
x=genome(60000,3,0); y=mut(x,0)
open(D+'dup.fa','w').write('>a one\n'+wrap(rs(3000)+x,80)+'\n>b two\n'+wrap(rs(7777)+y+rs(20),80)+'\n>c\n'+wrap(genome(52000,2,1),70)+'\n>d\n'+wrap(rc(x),70)+'\n>e\n'+wrap(x[:55000]+rs(1),70)+'\n')
open(D+'list','w').write('wm/g1.fa\n\nwm/g2.fa\n'); open(D+'list2','w').write('wm/g1.fa\nnosuch\n')
open(D+'ids1','w').write('>lcl|seq1\nchr1 x\n1\ngnl|X|c1\n'); open(D+'ids2','w').write('seq2\n\nNC_000001.1\tz\nref|NC_000002.1|\nchr2\n'); open(D+'ids3','w').write('nosuch\n'); open(D+'ids0','w').write('')
def nc(*a): p=subprocess.run([N+'windowmasker',*a],cwd=O+'/bd/db',capture_output=True); assert p.returncode==0,(a,p.stderr)
for g,u in((1,0),(2,0),(3,0),(3,5),(4,9),(4,0),(5,0),(0,0)):
    nm='wm/c%d_%d'%(g,u)
    for f in('ascii','binary','oascii','obinary'): nc('-mk_counts','-in','wm/g%d.fa'%g,'-out',nm+'.'+f,'-sformat',f,'-smem','8',*(['-unit',str(u)] if u else []),*(['-meta','some note: x'] if g==2 else []))
print(sorted((x,os.path.getsize(D+x)) for x in os.listdir(D)))
