"""usage: pssm.py O REPO: makes PSSM files in $O/bd/db/smp from $O/prog/smp, and the list $O/bd/smp.json"""
import sys,os,re,json,random,subprocess
O,repo=sys.argv[1:3]; D=O+'/bd/db/smp/'; os.makedirs(D,exist_ok=True); R=random.Random(4)
tok=re.compile(r"::=|[{},]|\"(?:[^\"]|\"\")*\"|'[0-9A-F\s]*'H|[^\s{},]+")
def parse(s):
    t=tok.findall(s); p=[t.index('::=')+1]
    def block():
        p[0]+=1; r=[]
        while t[p[0]]!='}':
            i=[]
            while t[p[0]] not in(',','}'):
                if t[p[0]]=='{': i.append(block())
                else: i.append(t[p[0]]); p[0]+=1
            r.append(i)
            if t[p[0]]==',': p[0]+=1
        p[0]+=1; return r
    return block()
def out(b):
    def f(x): return '{'+', '.join(' '.join(f(y) if isinstance(y,list) else y for y in i) for i in x)+'}\n'
    return 'PssmWithParameters ::= '+f(b)
def g(b,k): return next((i for i in b if i[0]==k),None)
def st(b,k,*v):
    i=g(b,k)
    if i: i[1:]=v
    else: b.append([k,*v])
def rm(b,k): b[:]=[i for i in b if i[0]!=k]
F=[]; AAL='-ABCDEFGHIKLMNPQRSTVWXYZU*OJ'
def base(n,cols):
    b=parse(open(O+'/prog/smp/d%d.smp'%n).read()); p=g(b,'pssm')[1]; L=int(g(p,'numColumns')[1]); a=R.randrange(0,L-cols+1)
    st(p,'numColumns',str(cols)); inst=g(g(p,'query')[2],'inst')[1]; st(inst,'length',str(cols))
    h=re.sub(r"[^0-9A-F]",'',g(inst,'seq-data')[2]); st(inst,'seq-data','ncbistdaa',"'"+h[2*a:2*(a+cols)]+"'H")
    for x in('intermediateData','finalData'):
        for i in g(p,x)[1]:
            if len(i[1])==28*L: i[1]=i[1][28*a:28*(a+cols)]
            elif len(i[1])==L: i[1]=i[1][a:a+cols]
    return b
def rows(p,x,k,n,cols,byrow):
    s=g(p,x) and g(g(p,x)[1],k)
    if not s: return
    v=s[1]; m=[v[28*c:28*c+n] for c in range(cols)]
    s[1]=[m[c][r] for r in range(n) for c in range(cols)] if byrow else [y for c in m for y in c]
V={}
def var(f): V[f.__name__]=f; return f
P=lambda b:g(b,'pssm')[1]; I=lambda b:g(P(b),'intermediateData')[1]; Fi=lambda b:g(P(b),'finalData')[1]; Q=lambda b:g(P(b),'query')[2]; C=lambda b:int(g(P(b),'numColumns')[1])
def resh(b,n,byrow):
    c=C(b); st(P(b),'numRows',str(n)); st(P(b),'byRow','TRUE' if byrow else 'FALSE')
    for x,k in(('intermediateData','weightedResFreqsPerPos'),('intermediateData','freqRatios'),('finalData','scores')): rows(P(b),x,k,n,c,byrow)
@var
def plain(b): pass
@var
def byrow(b): resh(b,28,True)
@var
def r26(b): resh(b,26,False)
@var
def r26row(b): resh(b,26,True)
@var
def r20(b): resh(b,20,False)
@var
def r1(b): resh(b,1,False)
@var
def freq(b): rm(P(b),'finalData')
@var
def freqrow(b): resh(b,28,True); rm(P(b),'finalData')
@var
def freq26(b): resh(b,26,False); rm(P(b),'finalData')
@var
def noparams(b): rm(b,'params')
@var
def norps(b): rm(g(b,'params')[1],'rpsdbparams')
@var
def freqnp(b): rm(P(b),'finalData'); rm(b,'params')
@var
def nogap(b): st(g(b,'params')[1],'rpsdbparams',[['matrixName','"BLOSUM62"']])
@var
def gapopen(b): st(g(b,'params')[1],'rpsdbparams',[['matrixName','"BLOSUM62"'],['gapOpen','9']])
@var
def b45(b): st(g(b,'params')[1],'rpsdbparams',[['matrixName','"BLOSUM45"'],['gapOpen','14'],['gapExtend','2']])
@var
def freqb45(b): b45(b); rm(P(b),'finalData')
@var
def badmat(b): st(g(b,'params')[1],'rpsdbparams',[['matrixName','"NOSUCH"'],['gapOpen','14'],['gapExtend','2']]); rm(P(b),'finalData')
@var
def badgap(b): st(g(b,'params')[1],'rpsdbparams',[['matrixName','"BLOSUM62"'],['gapOpen','2'],['gapExtend','7']]); rm(P(b),'finalData')
@var
def sc100(b):
    s=g(Fi(b),'scores'); s[1]=[[str(max(-32768,int(x[0])*100))] for x in s[1]]; st(Fi(b),'scalingFactor','100')
@var
def sc100thr(b): sc100(b); st(Fi(b),'wordScoreThreshold',[['115'],['10'],['-1']])
@var
def sc1(b): st(Fi(b),'scalingFactor','1')
@var
def thr(b): st(Fi(b),'wordScoreThreshold',[['105'],['10'],['-1']])
@var
def nodescr(b): rm(Q(b),'descr')
@var
def ids2(b): st(Q(b),'id',[['local','str','"loc%d"'%R.randrange(9999)],['gi',str(R.randrange(1,99999))]]) 
@var
def org(b): g(Q(b),'descr')[1].append(['org',[['taxname','"Homo sapiens"'],['db',[[[['db','"taxon"'],['tag','id','9606']]]]]]])
@var
def orgno(b): g(Q(b),'descr')[1].append(['org',[['taxname','"Homo sapiens"']]])
@var
def comma(b): g(Q(b),'descr')[1][0][1]='"acc%d, the title"'%R.randrange(999)
@var
def notitle(b): st(Q(b),'descr',[['comment','"no title"']])
@var
def eaa(b):
    i=g(Q(b),'inst')[1]; h=g(i,'seq-data')[2][1:-2]; st(i,'seq-data','ncbieaa','"'+''.join(AAL[int(h[k:k+2],16)] for k in range(0,len(h),2))+'"')
def cons(b,n):
    c=C(b); bl=[]
    for k in range(n): x=R.randrange(c-2); bl.append([[['start',str(x)],['stop',str(R.randrange(x,c))]]])
    g(b,'params')[1].append(['constraints',[['nblocks',str(n)],['blocks',bl],['loops',[]]]])
@var
def blocks(b): cons(b,3)
@var
def blocks0(b): cons(b,0)
@var
def blockscomma(b): comma(b); cons(b,2)
@var
def blocksnod(b): nodescr(b); cons(b,2)
@var
def blockscomment(b): notitle(b); cons(b,1)
@var
def noquery(b): rm(P(b),'query')
@var
def qset(b): i=g(P(b),'query'); q=i[2]; i[1:]=['set',[['seq-set',[['seq',q]]]]]
@var
def colsbad(b): st(P(b),'numColumns',str(C(b)+1))
@var
def rows0(b): st(P(b),'numRows','0')
@var
def rows29(b): st(P(b),'numRows','29')
@var
def noint(b): rm(P(b),'intermediateData')
@var
def neither(b): noint(b); rm(P(b),'finalData')
@var
def short(b): s=g(Fi(b),'scores'); s[1]=s[1][:-1]
@var
def short30(b): s=g(Fi(b),'scores'); s[1]=s[1][:-30]
@var
def long(b): g(Fi(b),'scores')[1].append(['3'])
@var
def shortrow(b): byrow(b); s=g(Fi(b),'scores'); s[1]=s[1][:-5]
@var
def fshort(b): s=g(I(b),'freqRatios'); s[1]=s[1][:-31]
@var
def flong(b): g(I(b),'freqRatios')[1].append([[['3'],['10'],['0']]])
@var
def fshortonly(b): fshort(b); rm(P(b),'finalData')
@var
def fzero(b): s=g(I(b),'freqRatios'); s[1]=[[[['0'],['10'],['0']]] for _ in s[1]]
@var
def fzeroonly(b): fzero(b); rm(P(b),'finalData')
@var
def nofreq(b): g(I(b),'freqRatios')[1]=[]
@var
def nows(b): rm(I(b),'weightedResFreqsPerPos')
@var
def noobsr(b): rm(I(b),'numIndeptObsr')
def rl(x): return [[[str(int(round(x*10**6)))],['10'],['-6']]]
def goodcd(b,lo=6,hi=12,n=20):
    c=C(b); w=[]
    for _ in range(c):
        v=[R.random()**4 for _ in range(28)]
        for k in(0,2,21,23,24,25,26,27): v[k]=0
        if n<20: v[n:]=[0]*(28-n)
        s=sum(v); v=[int(x/s*10**6) for x in v]; v[1]+=10**6-sum(v); w+=v
    st(I(b),'weightedResFreqsPerPos',[rl(x/1e6) for x in w]); o=[]
    while len(o)<c: o+=[R.uniform(lo,hi)]*R.choice([1,1,3,7])
    st(I(b),'numIndeptObsr',[rl(x) for x in o[:c]])
@var
def cd(b): goodcd(b)
@var
def cdlow(b): goodcd(b,2,4)
@var
def cdedge(b): goodcd(b,5,5)
@var
def cdsmall(b): goodcd(b,0.5,9)
@var
def cdbad(b): goodcd(b); g(I(b),'weightedResFreqsPerPos')[1][5]=rl(.3)
@var
def cdeps(b):
    goodcd(b); w=g(I(b),'weightedResFreqsPerPos')[1]; w[28*3+2]=rl(.00009)
@var
def cdrow(b): goodcd(b); resh(b,28,True)
@var
def cdrow0(b): goodcd(b); g(I(b),'weightedResFreqsPerPos')[1][-1]=rl(.25); resh(b,28,True)
@var
def cd26(b): goodcd(b); resh(b,26,False)
@var
def cd20(b): goodcd(b); resh(b,20,False)
@var
def cd2row(b): goodcd(b); resh(b,26,True)
@var
def cdfreq(b): goodcd(b); rm(P(b),'finalData')
@var
def cdobs(b): goodcd(b); g(I(b),'numIndeptObsr')[1].pop()
@var
def cdnear(b):
    goodcd(b); o=g(I(b),'numIndeptObsr')[1]
    for k in range(len(o)): o[k]=rl(7+k*.00006)
T={}; binok=[]
A=repo+'/reference/src/ncbi-blast-2.17.0+-src/c++/src/objects/'
mods=[A+x for x in('scoremat/scoremat.asn','general/general.asn','seqset/seqset.asn','seq/seq.asn','seqloc/seqloc.asn','seqfeat/seqfeat.asn','seqalign/seqalign.asn','pub/pub.asn','medline/medline.asn','biblio/biblio.asn','seqblock/seqblock.asn','seqres/seqres.asn','seqtable/seqtable.asn','seqcode/seqcode.asn','submit/submit.asn') if os.path.exists(A+x)]
import concurrent.futures as cf
jobs=[]
for v,f in V.items():
    for k in range(3 if v in('plain','freq','cd','byrow','blocks','cdrow') else 1):
        b=base(R.randrange(6),R.choice([12,30,60,90])); f(b); n='%s%s'%(v,k or ''); open(D+n+'.smp','w').write(out(b)); T.setdefault(v,[]).append(n)
        jobs.append(n)
for k in range(12):
    b=base(k%14,80); goodcd(b); cons(b,2); open(D+'m%d.smp'%k,'w').write(out(b)); jobs.append('m%d'%k)
def conv(n):
    r=subprocess.run([repo+'/target/cxx/c++/ReleaseMT/bin/datatool','-m',mods[0],'-M',' '.join(mods[1:]),'-v',D+n+'.smp','-e',D+n+'.bin','-t','PssmWithParameters'],capture_output=True)
    return n,r.returncode,r.stderr[-300:]
with cf.ThreadPoolExecutor(12) as ex: res=list(ex.map(conv,jobs))
binok=[n for n,c,e in res if c==0]
print(len(jobs),'files,',len(binok),'binary'); print([(n,e) for n,c,e in res if c][:3])
json.dump({'variants':T,'bin':binok},open(O+'/bd/smp.json','w'))
