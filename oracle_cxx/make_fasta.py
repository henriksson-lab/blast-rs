import random
r=random.Random(5)
def ids(prot,n):
    seen=set(); out=[]
    L='ABCDEFGHIJKLMNOPQRSTUVWXYZ'
    d=lambda k:''.join(r.choice('0123456789') for _ in range(k))
    l=lambda k:''.join(r.choice(L) for _ in range(k))
    while len(out)<n:
        k=r.randrange(11); v='.%d'%r.randrange(1,4)
        if prot:
            acc=l(3)+d(5)
            c=[f'gb|{acc}{v}|',f'emb|{acc}{v}|',f'sp|{r.choice("OPQ")}{d(1)}{l(1)}{d(2)}{d(1)}.{r.randrange(1,4)}|{l(4)}_HUMAN',f'ref|NP_{d(6)}{v}|',f'ref|WP_{d(9)}{v}|',
               f'pdb|{r.randrange(1,9)}{l(3)}|{r.choice(["A","B","a","AA","C1"])}',f'prf||{d(6)}{l(1)}',f'pir||{l(1)}{d(5)}',f'lcl|{r.choice(["prot","Seq_","x-"])}{d(4)}',f'lcl|{r.randrange(1,99999)}',f'gnl|{r.choice(["MyDB","CDD","ti","GNOMON"])}|{d(6)}'][k]
        else:
            acc=l(2)+d(6)
            c=[f'gb|{acc}{v}|',f'emb|{acc}{v}|',f'dbj|{acc}{v}|',f'ref|NM_{d(6)}{v}|',f'ref|XM_{d(9)}{v}|',f'tpg|BK{d(6)}{v}|',f'gb|{l(4)}01{d(6)}{v}|',f'gnl|ti|{r.randrange(1,2**31-1)}',f'lcl|{r.choice(["contig","Chr.","s|"[:1]])}{d(4)}',f'lcl|{r.randrange(1,99999)}',f'gnl|{r.choice(["MyDB","SRA","ti"])}|{d(6)}'][k]
        if c.lower() in seen: continue
        seen.add(c.lower())
        if r.random()<0.4 and k<5:
            gi=r.randrange(1,2**31-1)
            c=f'gi|{gi}|{c}'
        out.append(c)
    return out
def seq(a,n): return ''.join(r.choice(a) for _ in range(n))
for name,prot in(('prot',1),('nucl',0)):
    x=ids(prot,3000)
    with open(name+'.fa','w') as f:
        i=0
        while i<len(x):
            k=1 if r.random()<.8 else r.randrange(2,5)
            f.write('>'+'\x01'.join(f'{y} sequence {i+j}' for j,y in enumerate(x[i:i+k]))+'\n')
            f.write(seq('ACDEFGHIKLMNPQRSTVWY' if prot else 'ACGT'*20+'NRY',r.randrange(20,60))+'\n'); i+=k
