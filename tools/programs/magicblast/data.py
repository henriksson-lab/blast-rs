"""data.py DIR: a genome with introns and reads in all formats, for the set `magic` of ../search/cases.py; then data_binary.py DIR, and makeblastdb"""
import random,gzip,sys,os
o=sys.argv[1]; r=random.Random(5)
rs=lambda n:''.join(r.choice('ACGT') for _ in range(n))
rc=lambda s:s[::-1].translate(str.maketrans('ACGTNacgtn','TGCANtgcan'))
rep=rs(700)
chrs=[];tx=[]
for c in range(4):
    g=''
    for k in range(12):
        g+=rs(r.randint(300,2500))
        if r.random()<.4: g+=rep if r.random()<.5 else rc(rep)
        if r.random()<.2: g+=r.choice('ACGT')*r.randint(20,60)
        ex=[rs(r.randint(40,300)) for _ in range(r.randint(2,6))]
        t=''.join(ex); m=ex[0]
        for e in ex[1:]:
            sig=r.choice([('GT','AG')]*6+[('GC','AG'),('AT','AC'),('GA','AG'),('CC','TT')])
            m+=sig[0]+rs(r.randint(40,r.choice([300,3000])))+sig[1]+e
        if r.random()<.5: m=rc(m)
        g+=m; tx.append(t)
    if c==2: g=g[:5000]+'N'*150+g[5000:]
    chrs.append(g)
w=lambda f,s:open(o+'/'+f,'w').write(s)
fa=lambda l:''.join('>%s\n%s\n'%(n,'\n'.join(s[i:i+80] for i in range(0,len(s),80))) for n,s in l)
w('genome.fa',fa([('NC_00000%d.1 chr %d'%(i+1,i+1),g) for i,g in enumerate(chrs)]))
w('genloc.fa',fa([('chr%d some title'%(i+1),g) for i,g in enumerate(chrs)]))
w('tx.fa',fa([('tx%d'%(i+1),g) for i,g in enumerate(tx)]))
w('taxmap.txt',''.join('NC_00000%d.1 %d\n'%(i+1,[9606,9606,10090,562][i]) for i in range(4)))
def mut(s,p):
    x=''
    for ch in s:
        q=r.random()
        if q<p: x+=r.choice('ACGT')
        elif q<p*1.2: pass
        elif q<p*1.4: x+=ch+r.choice('ACGT')
        elif q<p*1.5: x+='N'
        else: x+=ch
    return x
def frag(L):
    src=r.choice(tx) if r.random()<.6 else r.choice(chrs)
    n=r.randint(L,L*3)
    a=r.randint(0,max(0,len(src)-n)); f=src[a:a+n]
    return rc(f) if r.random()<.5 else f
def pair():
    q=r.random(); L=r.choice([30,50,75,100,150]); p=r.choice([0,0,.01,.03,.08])
    f=frag(L); a=mut(f[:L],p); b=mut(rc(f)[:L],p)
    if q<.06: b=rs(L)
    elif q<.1: a=rs(L)
    elif q<.13: a=rs(L);b=rs(L)
    elif q<.18: b=mut(frag(L)[:L],p)
    elif q<.21: b=mut(f[-L:],p)
    elif q<.23: a='AT'*(L//2)
    elif q<.25: a='A'*L
    elif q<.27: b=a[:10]+'N'*(L-10)
    elif q<.29: a=a[:12]
    elif q<.33: a=a+rs(25)
    elif q<.36: a=rs(40)+a
    return a or 'A',b or 'C'
ps=[pair() for _ in range(600)]
ql=lambda s:''.join(chr(33+r.randint(2,40)) for _ in s)
w('r1.fa',''.join('>r%d.1 desc\n%s\n'%(i,a) for i,(a,b) in enumerate(ps)))
w('r2.fa',''.join('>r%d.2 desc\n%s\n'%(i,b) for i,(a,b) in enumerate(ps)))
w('inter.fa',''.join('>r%d/1\n%s\n>r%d/2\n%s\n'%(i,a,i,b) for i,(a,b) in enumerate(ps)))
w('r1.fastc',''.join('>r%d\n%s><%s\n'%(i,a,b) for i,(a,b) in enumerate(ps)))
q=[(ql(a),ql(b)) for a,b in ps]
w('r1.fq',''.join('@r%d.1 d\n%s\n+\n%s\n'%(i,a,q[i][0]) for i,(a,b) in enumerate(ps)))
w('r2.fq',''.join('@r%d.2 d\n%s\n+\n%s\n'%(i,b,q[i][1]) for i,(a,b) in enumerate(ps)))
w('inter.fq',''.join('@r%d.1\n%s\n+\n%s\n@r%d.2\n%s\n+\n%s\n'%(i,a,q[i][0],i,b,q[i][1]) for i,(a,b) in enumerate(ps)))
w('long.fa',''.join('>long%d\n%s\n'%(i,mut(frag(1200),.05)) for i in range(40)))
w('odd.fa',ps[0][0]+'\n>lcl|x1\n'+ps[1][0]+'\n>gi|123|ref|NM_000001.1| tt\n'+ps[2][0].lower()+'\n>ref|NM_000002.1|\n'+ps[3][0]+'\n>gnl|SRA|SRR1.1.1 z\n'+ps[4][0]+'\n>empty\n>\n'+ps[5][0]+'\n')
def ent(n,s,qual,title=True,length=True):
    d='descr { title "%s desc" } ,\n'%n if title else ''
    ln='length %d ,'%len(s) if length else ''
    a='''annot { { data graph { { title "Phred Quality" , loc whole local str "%s" , numval %d , graph byte { max 60 , min 0 , axis 0 , values '%s'H } } } } }'''%(n,len(s),''.join('%02X'%(ord(c)-33) for c in qual))
    return 'Seq-entry ::= seq {\n id { local str "%s" } ,\n %s inst { repr raw , mol na , %s seq-data iupacna "%s" } ,\n %s }\n'%(n,d,ln,s,a)
w('r1.asn',''.join(ent('r%d.1'%i,a,q[i][0],i%3>0) for i,(a,b) in enumerate(ps)))
w('r2.asn',''.join(ent('r%d.2'%i,b,q[i][1],i%3>0) for i,(a,b) in enumerate(ps)))
w('inter.asn',''.join(ent('r%d.1'%i,a,q[i][0])+ent('r%d.2'%i,b,q[i][1]) for i,(a,b) in enumerate(ps)))
w('trunc.asn',''.join(ent('r%d.1'%i,a,q[i][0]) for i,(a,b) in enumerate(ps[:5]))[:-60])
w('nolen.asn',''.join(ent('r%d.1'%i,a,q[i][0],True,i!=3) for i,(a,b) in enumerate(ps[:5])))
w('garb.asn',''.join(ent('r%d.1'%i,a,q[i][0]) for i,(a,b) in enumerate(ps[:3]))+'rubbish here\n')
w('set.asn','Seq-entry ::= set { seq-set { '+ent('a',ps[0][0],q[0][0]).split('::=')[1]+' } }\n')
w('empty.fa','')
w('trunc.fq',''.join('@r%d.1 d\n%s\n+\n%s\n'%(i,a,q[i][0]) for i,(a,b) in enumerate(ps[:5]))[:-70])
for f in ['r1.fa','r2.fa','r1.fq','r2.fq','genloc.fa']:
    open(o+'/'+f+'.gz','wb').write(gzip.compress(open(o+'/'+f,'rb').read(),mtime=0))
w('gis.txt','NC_000001.1\nNC_000003.1\n')
