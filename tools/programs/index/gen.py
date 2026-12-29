import random,subprocess,sys,os
O=sys.argv[1]; N=O+'/ncbi-bin/ncbi-blast-2.17.0+/bin/'; D=O+'/idx/db/'
r=random.Random(5)
def rs(n): return ''.join(r.choices('ACGT',k=n))
def mut(s,p): return ''.join(c if r.random()>p else r.choice(['A','C','G','T','','AC']) for c in s)
def dirty(s,k):
    s=list(s)
    for _ in range(k):
        i=r.randrange(len(s)); n=r.choice([1,1,2,15,60,200])
        s[i:i+n]=list((r.choice('NNNRYKM'))*len(s[i:i+n]))
    return ''.join(s)
def low(s,k):
    for _ in range(k):
        i=r.randrange(len(s)); n=r.randrange(10,120); s=s[:i]+s[i:i+n].lower()+s[i+n:]
    return s
fam=[rs(r.randrange(300,3000)) for _ in range(12)]
def seqs(n,lens):
    out=[]
    for i in range(n):
        L=r.randrange(*lens); s=rs(L)
        if L>400 and r.random()<.7:
            f=mut(r.choice(fam),r.choice([0,.01,.03,.08])); j=r.randrange(L); s=s[:j]+f+s[j:]
        out.append(s)
    return out
def w(name,ss):
    with open(D+name,'w') as f:
        for i,s in enumerate(ss):
            f.write('>s%d%s\n'%(i,r.choice([' some title',' x. ','','\ttab here']))); 
            for j in range(0,len(s),80): f.write(s[j:j+80]+'\n')
sm=[low(dirty(s,r.randrange(3)),r.randrange(3)) if len(s)>20 else s for s in seqs(300,(1,2500))]
w('small.fa',sm)
rep=rs(37); 
big=[dirty(low(dirty(s,20),30),3) for s in (rs(5200000),rs(5000000),rs(300000))]
big[0]=big[0][:4999000]+fam[0]+fam[1]+rep*200+big[0][4999000+len(fam[0]+fam[1])+37*200:]
w('big.fa',big[:1]+sm[:40]+big[1:2]+sm[40:120]+big[2:])
w('mid.fa',[dirty(s,2) for s in seqs(900,(100,6000))])
q=[]
for _ in range(40):
    k=r.randrange(5000000); s=r.choice(sm+[big[0][4998000:5012000],big[0][k:k+4000]]+fam).upper()
    a=r.randrange(max(1,len(s)-30)); q.append(mut(s[a:a+r.randrange(30,3000)],r.choice([0,.01,.05])))
w('q.fa',[x or 'ACGT' for x in q]); w('q1.fa',[fam[0]+rs(200)+fam[3]])
def run(*a): subprocess.run(a,cwd=D,check=True,stdout=subprocess.DEVNULL)
for db in ('small','big','mid'):
    run(N+'convert2blastmask','-in',db+'.fa','-masking_algorithm','repeat','-masking_options','x','-outfmt','maskinfo_asn1_bin','-out',db+'.m1')
    run(N+'dustmasker','-in',db+'.fa','-outfmt','maskinfo_asn1_bin','-out',db+'.m2')
    run(N+'makeblastdb','-in',db+'.fa','-dbtype','nucl','-out',db,'-title',db,'-mask_data',db+'.m1,'+db+'.m2')
run(N+'makeblastdb','-in','mid.fa','-dbtype','nucl','-out','vols','-title','vols','-max_file_sz','1MB') if 1 else 0
run(N+'makeblastdb','-in','small.fa','-dbtype','nucl','-out','parsed','-title','p','-parse_seqids')
