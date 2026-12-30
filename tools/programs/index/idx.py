"""compares makembindex of NCBI and ours: messages, exit code, all files"""
import sys,os,subprocess,tempfile,shutil,re,random,concurrent.futures as cf,time
O,repo=sys.argv[1:3]; P=os.environ.get('P','quick'); filt=sys.argv[3] if len(sys.argv)>3 else ''
N=O+'/ncbi-bin/ncbi-blast-2.17.0+/bin/makembindex'; R=repo+'/target/'+P+'/makembindex'; D=O+'/idx/db/'
cs=[]
for db in ['small','big','mid','vols','parsed','both','small vols','big mid']:
    cs.append(['-input',db])
    cs.append(['-input',db,'-legacy','false','-idmap','true','-volsize','2'])
for a in ['-legacy false -stride 1','-legacy false -stride 16','-legacy false -stride 7 -ws_hint 40','-legacy false -ws_hint 5','-legacy false -ws_hint 16','-legacy false -nmer 8','-nmer 11 -idmap true','-legacy false -nmer 13 -ws_hint 100 -stride 3','-stride 3','-ws_hint 30','-db_mask 11','-db_mask 40','-db_mask dust','-db_mask repeat -legacy false -stat st','-db_mask 12','-db_mask nosuch','-show_filters','-output o','-stat st','-verbosity quiet','-verbosity verbose','-volsize 1','-volsize 0','-nmer 7','-nmer 16','-iformat fasta','-iformat x','-legacy false -stride 200 -ws_hint 700','-idmap true -volsize 1 -legacy false -stride 1']:
    for db in ['small','mid','big']: cs.append(['-input',db]+a.split())
for a in ['','-idmap true','-legacy false -stride 2 -idmap true','-volsize 1 -idmap true','-legacy false -volsize 1 -nmer 9','-stat s']:
    for f in ['small.fa','big.fa','mid.fa','odd.fa','empty.fa','nosuch.fa','parsed.fa']: cs.append(['-old_style_index','true','-output','o','-input',f]+a.split())
    for db in ['small','big','vols','parsed','both']: cs.append(['-old_style_index','true','-output','o','-iformat','blastdb','-input',db]+a.split())
cs+=[['-input','small','-legacy','false','-stride','200'],[],['-help'],['-h'],['-version'],['-input','nosuch'],['-db_mask','11'],['-show_filters'],['-old_style_index','true','-input','small.fa'],['-old_style_index','true','-show_filters','-input','small.fa'],['-old_style_index','true','-show_filters','-iformat','blastdb','-input','small'],['-old_style_index','true','-db_mask','11','-input','small.fa'],['-old_style_index','true','-db_mask','11','-iformat','blastdb','-input','small','-output','o'],['-old_style_index','true','-db_mask','dust','-iformat','blastdb','-input','big','-output','o'],['-old_style_index','true','-output','nodir/o','-input','small.fa'],['-old_style_index','true','-output','o']]
norm=lambda t: re.sub(rb'"[^"\n]*\.(cpp|hpp|rs)", line \d+: (\w+: \([\w: ]+\))( (ncbi::[^\n]*?\(\) )?-)?',rb'\2',re.sub(rb', build \w+ \d+ \d+ [\d:]+',b'',t))
def one(b,args,d):
    os.mkdir(d)
    for f in os.listdir(D): os.link(D+f,d+'/'+f)
    old=set(os.listdir(d)); t=time.time()
    try: r=subprocess.run(['/usr/bin/sandbox-exec','-p','(version 1)(allow default)(deny network*)']+[b]+args,cwd=d,env={'PATH':'/usr/bin:/bin','HOME':d},capture_output=True,stdin=open(D+'small.fa'),timeout=8 if args[-4:]==['-legacy','false','-stride','200'] else 45)
    except subprocess.TimeoutExpired: return ('TIMEOUT',b'',b'',{},12)
    return (r.returncode,norm(r.stdout).replace(b.encode(),b''),norm(r.stderr).replace(b.encode(),b''),{f:open(d+'/'+f,'rb').read() for f in sorted(set(os.listdir(d))-old)},time.time()-t)
def run(a):
    d=tempfile.mkdtemp(dir=O+'/idx')
    try: x=one(N,a,d+'/a'); shutil.rmtree(d+'/a'); y=one(R,a,d+'/a')
    finally: shutil.rmtree(d)
    o=[]
    for i,n in enumerate(['exit','stdout','stderr']):
        if x[i]!=y[i]: o.append('  %s:\n    ncbi %s\n    ours %s'%(n,str(x[i])[:600],str(y[i])[:600]))
    for f in sorted(set(x[3])|set(y[3])):
        p,q=x[3].get(f),y[3].get(f)
        if p!=q:
            k=None if p is None or q is None else next((i for i in range(min(len(p),len(q))) if p[i]!=q[i]),min(len(p),len(q)))
            o.append('  file %s: %s %s first difference %s'%(f,p and len(p),q and len(q),k))
    return a,o,x[4],y[4],len(x[3]),x[0]
cs=[c for c in cs if filt in ' '.join(c)]
bad=nf=0; ta=tb=0; codes={}
with cf.ThreadPoolExecutor(int(os.environ.get('J','8'))) as ex:
    for a,o,s,t,n,c in ex.map(run,cs):
        ta+=s; tb+=t; nf+=n; codes[c]=codes.get(c,0)+1
        if o:
            bad+=1
            if bad<=int(os.environ.get('MAX','15')): print('DIFF',' '.join(a)); print('\n'.join(o))
print(len(cs),'cases',bad,'differ;',nf,'files; exit codes',codes,'time ncbi %.0f ours %.0f'%(ta,tb))
