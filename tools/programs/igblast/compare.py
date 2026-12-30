# usage: compare.py WORK CASES: runs each command line with NCBI's IgBLAST and with ours. REF: directory of NCBI's programs,
# OURS: our binary, J: how many at a time, SHOW: how many differences in full
import subprocess,sys,os,re,shlex,concurrent.futures as cf,time
O=os.path.abspath(sys.argv[1])
ref=os.environ.get('REF',O+'/ig/mac/ncbi-igblast-1.22.0/bin'); ours=os.path.abspath(os.environ.get('OURS','target/release/blast-rs'))
env=dict(os.environ,IGDATA=O+'/ig/mac/ncbi-igblast-1.22.0',BLAST_USAGE_REPORT='false'); T=O+'/ig/t/gen'
env['PATH']='/usr/bin:/bin'
def norm(b,err):
    if err:
        b=re.sub(rb'"[^"]*", line \d+',b'"F", line N',b)
        b=b.replace(b'blast-rs ',b'').replace(b'ncbi::CMemoryFileMap::CMemoryFileMap() ',b'')
        b=re.sub(rb'WORKER: T\d+ BATCH # \d+',b'WORKER: T',b)
        b=b'\n'.join(sorted(b.split(b'\n')))
    return b
def run(a):
    r=subprocess.run(a,cwd=T,env=env,capture_output=True,stdin=subprocess.DEVNULL,timeout=int(os.environ.get('LIMIT','300')))
    return r.returncode,norm(r.stdout,0),norm(r.stderr,1)
def one(line):
    a=shlex.split(line); t0=time.time()
    x=run(['/usr/bin/sandbox-exec','-p','(version 1)(allow default)(deny network*)',ref+'/'+a[0]]+a[1:]); t1=time.time()
    y=run(['/usr/bin/sandbox-exec','-p','(version 1)(allow default)(deny network*)',ours]+a); t2=time.time()
    return line,x,y,t1-t0,t2-t1
cases=[l.strip() for l in open(sys.argv[2]) if l.strip() and l[0]!='#']
show=int(os.environ.get('SHOW','3')); bad=0; nb=0
D=O+'/ig/db'
S={'$HV':f'-germline_db_V {D}/airr_c_human/airr_c_human_ig.V -germline_db_J {D}/airr_c_human/airr_c_human_ig.J -germline_db_D {D}/airr_c_human/airr_c_human_igh.D -organism human',
'$MV':f'-germline_db_V {D}/mouse_gl_VDJ/mouse_gl_V -germline_db_J {D}/mouse_gl_VDJ/mouse_gl_J -germline_db_D {D}/mouse_gl_VDJ/mouse_gl_D -organism mouse',
'$RV':f'-germline_db_V {D}/rhesus_monkey_VJ/rhesus_monkey_V -germline_db_J {D}/rhesus_monkey_VJ/rhesus_monkey_J -germline_db_D {D}/airr_c_human/airr_c_human_igh.D -organism rhesus_monkey',
'$C':f'-c_region_db {D}/ncbi_human_c_genes/ncbi_human_c_genes','$D':D,'$T':O+'/ig/t','$X':O+'/ig/mac/ncbi-igblast-1.22.0/optional_file','$I':O+'/ig/mac/ncbi-igblast-1.22.0/internal_data'}
def sub_(l):
    for k in sorted(S,key=len,reverse=True): l=l.replace(k,S[k])
    return l
tx=ty=0
with cf.ThreadPoolExecutor(int(os.environ.get('J','5'))) as ex:
    for (line,x,y,a,b),orig in zip(ex.map(one,map(sub_,cases)),cases):
        tx+=a;ty+=b;nb+=len(x[1])
        if x==y: continue
        bad+=1
        if bad>show: print('DIFF',orig,x[0],y[0]); continue
        print('DIFF',orig,'exit',x[0],y[0])
        for k,n in((1,'out'),(2,'err')):
            if x[k]!=y[k]:
                p,q=x[k].split(b'\n'),y[k].split(b'\n'); d=[i for i in range(min(len(p),len(q))) if p[i]!=q[i]]
                print(' ',n,'lines',len(p),len(q),'differing',len(d))
                for i in d[:4] or [min(len(p),len(q))-1]: 
                    u=p[i] if i<len(p) else b''; v=q[i] if i<len(q) else b''
                    c=next((c for c in range(min(len(u),len(v))) if u[c]!=v[c]),0); s=max(0,c-80)
                    print('   ',i,'ncbi',u[s:c+150]); print('   ',i,'ours',v[s:c+150])
print(len(cases),'cases',bad,'differ;',nb,'bytes; ncbi %.0f s ours %.0f s'%(tx,ty))
