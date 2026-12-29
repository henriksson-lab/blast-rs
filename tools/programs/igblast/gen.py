# usage: gen.py DIR: makes the queries DIR/gen/*.fa from the germline genes DIR/*.fa (setup.sh gets those):
# rearranged, mutated, cut, on both strands
import random,sys
T=sys.argv[1]
def fa(n):
    r=[];
    for l in open(f'{T}/{n}'):
        if l[0]=='>': r.append([l[1:].split()[0],''])
        else: r[-1][1]+=l.strip().upper()
    return r
rnd=random.Random(7)
def mut(s,p,q,abc):
    o=''
    for c in s:
        x=rnd.random()
        if x<p: o+=rnd.choice(abc)
        elif x<p+q: pass
        elif x<p+2*q: o+=c+''.join(rnd.choice(abc) for _ in range(rnd.randint(1,4)))
        else: o+=c
    return o
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
def rnds(a,b): return ''.join(rnd.choice('ACGT') for _ in range(rnd.randint(a,b)))
def make(V,D,J,C,n,f):
    with open(f,'w') as o:
        for i in range(n):
            v=rnd.choice(V); heavy=('H' in v[0][:4]) or rnd.random()<.3
            js=[j for j in J if ('H' in j[0][:4])==heavy] or J
            j=rnd.choice(js); d=rnd.choice(D)
            p=rnd.choice([0,0,.01,.03,.08,.15]); q=rnd.choice([0,0,0,.002,.01])
            s=v[1][:len(v[1])-rnd.randint(0,8)]+rnds(0,10)
            if heavy: s+=d[1][rnd.randint(0,4):len(d[1])-rnd.randint(0,4)]+rnds(0,10)
            k=rnd.random()
            if k<.9: s+=j[1][rnd.randint(0,8):len(j[1])-(rnd.choice([0,0,1,2,5]))]
            if C and rnd.random()<.5: s+=rnd.choice(C)[1][:rnd.randint(20,300)]
            s=mut(s,p,q,'ACGT')
            if rnd.random()<.3: s=s[rnd.randint(1,120):]
            if rnd.random()<.3: s=rnds(5,120)+s
            if rnd.random()<.2: s=s+rnds(5,90)
            if rnd.random()<.05: s=s[:rnd.randint(20,60)]
            if rnd.random()<.03: k2=rnd.randrange(len(s)); s=s[:k2]+'N'*5+s[k2:]
            if rnd.random()<.35: s=rc(s)
            if i%40==39: s=rnds(80,300)
            nm=rnd.choice([f'q{i}',f'q{i} some title {v[0]}',f'read_{i}/1 a longer title that goes on beyond forty five letters {j[0]}'])
            o.write(f'>{nm}\n'); 
            for x in range(0,len(s),70): o.write(s[x:x+70]+'\n')
hV,hD,hJ=fa('human_V.fa'),fa('human_D.fa'),fa('human_J.fa'); C=fa('ncbi_human_c_genes.fa')
mV,mD,mJ=fa('mouse_gl_V.fa'),fa('mouse_gl_D.fa'),fa('mouse_gl_J.fa')
make(hV,hD,hJ,C,150,f'{T}/gen/h.fa'); make(mV,mD,mJ,None,150,f'{T}/gen/m.fa')
make(fa('rhesus_monkey_V.fa'),hD,fa('rhesus_monkey_J.fa'),None,60,f'{T}/gen/r.fa')
make(hV,hD,hJ,C,2000,f'{T}/gen/h2k.fa')
# repeated clones
seqs=open(f'{T}/gen/h.fa').read().split('>')[1:]
with open(f'{T}/gen/clone.fa','w') as o:
    for i in range(200):
        n,s=rnd.choice(seqs[:25]).split('\n',1); s=''.join(s.split())
        s=mut(s,rnd.choice([0,0,.003]),0,'ACGT'); o.write(f'>c{i}\n{s}\n')
for a,b in(('human_Vp.fa','hp'),('mouse_Vp.fa','mp')):
    V=fa(a)
    with open(f'{T}/gen/{b}.fa','w') as o:
        for i in range(120):
            v=rnd.choice(V); s=mut(v[1],rnd.choice([0,.02,.1,.3]),rnd.choice([0,0,.01]),'ACDEFGHIKLMNPQRSTVWY')
            if rnd.random()<.6: s+=''.join(rnd.choice('ACDEFGHIKLMNPQRSTVWY') for _ in range(rnd.randint(2,15)))+'WGQGTLVTVSS'
            if rnd.random()<.3: s=s[rnd.randint(1,40):]
            o.write(f'>p{i} {v[0]}\n{s}\n')
