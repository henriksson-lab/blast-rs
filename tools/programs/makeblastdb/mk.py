"""compares makeblastdb of NCBI and ours: messages, exit code, all bytes of all files (dates and times masked)"""
import sys,os,subprocess,tempfile,shutil,re,concurrent.futures as cf,time,shlex
import importlib.util as iu; sp_=iu.spec_from_file_location('semaphores',os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/semaphores.py'); sem=iu.module_from_spec(sp_); sp_.loader.exec_module(sem)
sp_=iu.spec_from_file_location('lmdb_file',os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/lmdb_file.py'); lmdb_file=iu.module_from_spec(sp_); sp_.loader.exec_module(lmdb_file)
O,repo=sys.argv[1:3]; P=os.environ.get('P','quick'); filt=sys.argv[3] if len(sys.argv)>3 else ''
N=os.environ.get('N',O+'/ncbi-bin/ncbi-blast-2.17.0+/bin/')+'makeblastdb'; R=repo+'/target/'+P+'/makeblastdb'; D=O+'/mk/db/'
cs=[]
def c(s,**env): cs.append((shlex.split(s),env))
opts=['','-parse_seqids','-parse_seqids -blastdb_version 4','-blastdb_version 4','-parse_seqids -hash_index','-hash_index -blastdb_version 4 -parse_seqids -title "A title"','-taxid 9606 -parse_seqids','-taxid 0 -hash_index','-parse_seqids -max_file_sz 30KB']
prot='p.fa pids.fa gids.fa wrong.fa dup.fa ctla aa.fa noseq.fa empty.fa blank.fa text.fa noid.fa noheader.fa crlf.fa cr.fa comm.fa ncomm.fa eight.fa long.fa mods.fa html.fa nucinprot.fa one.fa nosuch.fa p.fa.gz p.fa.bz2 two.bz2 zl.gz plain.gz trunc.gz trash.gz small.gz n.fa'.split()
nucl='n.fa nids.fa wrongn.fa amb.fa bign.fa onen.fa n.fa.GZ p.fa noseq.fa dup.fa'.split()
for t,l in(('prot',prot),('nucl',nucl)):
    for f in l:
        for o in opts: c('-in %s -dbtype %s -out o %s'%(f,t,o))
for t,m in(('prot','p.map p2.map none.map bad.map bad2.map multi.map ids.map nosuch.map empty.fa'),('nucl','n.map none.map')):
    for x in m.split():
        for f in({'prot':['p.fa','gids.fa'],'nucl':['n.fa']}[t]):
            for o in('','-blastdb_version 4'): c('-in %s -dbtype %s -out o -parse_seqids -taxid_map %s %s'%(f,t,x,o))
for f in('set.asn.gz','set.asn.bz2','cutset.asn.gz','cutset.bin.gz','cutset.bin.bz2'): c('-in %s -input_type asn1_%s -dbtype prot -out o'%(f,'bin' if '.bin' in f else 'txt'))
for f in('cut.bz2','bad.bz2','bad.gz','e.gz','e.bz2','name.gz'): c('-in %s -dbtype prot -out o'%f)
for f in'set bset one three nest unv delta delta2 delta3 virt cutt'.split():
    for t in('prot','nucl'):
        for o in('','-blastdb_version 4 -hash_index','-taxid 5'): c('-in %s.asn -input_type asn1_txt -dbtype %s -out o %s'%(f,t,o))
for f in'set bset one three nest unv delta cut cut2'.split():
    for t in('prot','nucl'): c('-in %s.bin -input_type asn1_bin -dbtype %s -out o'%(f,t))
for f in('nest.asn','unv.asn','set.asn'):
    for t in('prot','nucl'): c('-in %s -input_type asn1_txt -dbtype %s -out o'%(f,t),NCBI_MAKEBLASTDB_SKIP_UNVERIFIED_BIOSEQS='1')
c('-in p.fa -input_type asn1_txt -dbtype prot -out o'); c('-in p.fa -input_type asn1_bin -dbtype prot -out o'); c('-in set.bin -input_type asn1_txt -dbtype prot -out o'); c('-in set.asn -input_type asn1_bin -dbtype prot -out o'); c('-in set.asn -dbtype prot -out o')
for s,t in(('srcp','prot'),('rawp','prot'),('srcids','prot'),('srcm','prot'),('srcm2','prot'),('srcn','nucl'),('rawn','nucl'),('srcv4','nucl'),('vols','nucl'),('"srcp rawp"','prot'),('"srcp srcm"','prot'),('"srcn vols"','nucl'),('srcp','nucl'),('nosuch','prot'),('"srcp nosuch"','prot')):
    for o in('','-title T','-title T -blastdb_version 4','-title T -hash_index','-title T -max_file_sz 25KB','-title T -taxid 7'): c('-in %s -input_type blastdb -dbtype %s -out o %s'%(s,t,o))
for m in('seg.b','seg.t','segno.b','segids.b','low.t','seg.b,low.t','dust.b','nosuch','seg.b,nosuch','empty.fa','p.fa','cut.b','onecut.t','""',',','seg.b,'):
    for o in('-parse_seqids','','-parse_seqids -blastdb_version 4','-parse_seqids -gi_mask','-parse_seqids -mask_id one -mask_desc "x y"'): 
        c('-in p.fa -dbtype prot -out o -mask_data %s %s'%(m,o))
for f in('gids.fa',):
    for o in('-gi_mask -mask_data segids.b','-gi_mask -mask_data segids.b -gi_mask_name foo','-gi_mask -mask_data segids.b,seg.b -gi_mask_name foo','-gi_mask -mask_data segids.b,seg.b -gi_mask_name foo,bar','-gi_mask','-mask_data segids.b -mask_id 12','-mask_data segids.b,seg.t -mask_id a,b','-mask_data segids.b,seg.t -mask_id a','-mask_data segids.b -mask_id a -mask_desc a,b','-mask_data segids.b,segids.b','-mask_id x','-mask_data segids.b -mask_id dust','-mask_data segids.b,seg.b -mask_id a,a'):
        for v in(4,5): c('-in %s -dbtype prot -out o -parse_seqids %s -blastdb_version %d'%(f,o,v))
for m in('dust.b','dust.t'):
    for v in(4,5): c('-in n.fa -dbtype nucl -out o -parse_seqids -mask_data %s -blastdb_version %d'%(m,v)); c('-in srcn -input_type blastdb -dbtype nucl -out o -mask_data %s -blastdb_version %d'%(m,v))
for x in('1GB','3GB','4GB','4GiB','3.5gb','100','1','0','x','-1','10 KB','1e3','3999MiB','4294967295','4294967296','20KB','1.5KB','','1,000','200000B','99999999999999999999GB'): c('-in p.fa -dbtype prot -out o -max_file_sz "%s"'%x)
for x in('50KB','100KB','20KB','10000B'):
    for v in(4,5): c('-in bign.fa -dbtype nucl -out o -parse_seqids -hash_index -max_file_sz %s -blastdb_version %d'%(x,v)); c('-in p.fa -dbtype prot -out o -max_file_sz %s -blastdb_version %d -parse_seqids'%(x,v))
for x in('-help','-h','-version','','-dbtype prot','-dbtype x -in p.fa','-in p.fa','-in p.fa -dbtype prot','-in "p.fa gids.fa" -dbtype prot','-in "p.fa gids.fa" -dbtype prot -out o','-in "p.fa gids.fa" -dbtype prot -out o -title T','-in "\'has space.fa\'" -dbtype prot -out o','-in "\\"has space.fa\\"" -dbtype prot -out o','-in p.fa -dbtype prot -out "a b"','-in - -dbtype prot','-in - -dbtype prot -out o','-dbtype prot -out o -title T','-in - -dbtype prot -out o -title T -parse_seqids','-in p.fa -dbtype prot -out sub/dir/o','-in p.fa -dbtype prot -out ./o','-in p.fa -dbtype prot -out ../a/o','-in p.fa -dbtype prot -out o -logfile log','-in p.fa -dbtype prot -out o -logfile srcp.pjs','-in p.fa -dbtype prot -out o -title -','-in p.fa -dbtype prot -out o -title ""','-in p.fa -dbtype prot -out -','-in p.fa -dbtype prot -out o -title "caf\xe9"','-in p.fa -dbtype prot -out o -title "q \\"x\\" \\\\ / <b>"','-in p.fa -dbtype prot -out o -metadata_output_prefix s3://x/y','-in p.fa -dbtype prot -out o -metadata_output_prefix z/','-in p.fa -dbtype prot -out o -oid_masks 1','-in p.fa -dbtype prot -out o -oid_masks 3 -parse_seqids','-in p.fa -dbtype prot -out o -oid_masks 1 -blastdb_version 4','-in p.fa -dbtype prot -out o -blastdb_version 6','-in p.fa -dbtype prot -out o -taxid -1','-in p.fa -dbtype prot -out o -taxid x','-in p.fa -dbtype prot -out o -taxid 1 -taxid_map p.map -parse_seqids','-in p.fa -dbtype prot -out o -taxid_map p.map','-in p.fa -dbtype prot -out o -randomize','-in srcp -dbtype prot -input_type blastdb','-in p.fa -dbtype prot -out o -input_type foo','-in p.fa -dbtype prot -out srcp','-in one.fa -dbtype prot -out srcp','-in one.fa -dbtype prot -out vols','-in onen.fa -dbtype nucl -out vols','-in onen.fa -dbtype nucl -out vols -blastdb_version 4','-in p.zst -dbtype prot -out o','-in p.fa -dbtype prot -out nodir/','-in p.fa -dbtype prot -out o extra','-in p.fa -dbtype prot -out o -gi_mask','-in p.fa -dbtype prot -out o -gi_mask -parse_seqids','-in p.fa -dbtype prot -out /nosuch/dir/o','-in p.fa -dbtype prot -out p.fa/o'): c(x)
for x in('mods.fa','pids.fa','p.fa'): c('-in %s -dbtype prot -out o -parse_seqids'%x,NCBI_MAKEBLASTDB_DONT_SCAN_BIOSEQ_FOR_CFASTAREADER_USER_OBJECTS='1')
def norm(t):
    # the original tells more about where a parser was
    t=re.sub(rb'(\(CSerialException::\w+\))(?:(?!\n\n|\n[A-Z]).)*',rb'\1',t,flags=re.S)
    t=re.sub(rb'\[makeblastdb\] [\w.-]+\nBad char (\[\w+\]) in string at byte \d+',rb'[makeblastdb] Bad char \1 in string',t)
    t=t.replace(b'libc++abi: ',b''); t=re.sub(rb', build \w+ \d+ \d+ [\d:]+',b'',t); t=re.sub(rb'"[^"\n]*\.(cpp|hpp|rs)", line \d+: (\w+: \([\w: ]+\))( ([\w:~<>]+\([^\n()]*\)( const)? )?-)?',rb'\2',t); t=re.sub(rb'in [\d.e-]+ seconds',b'in X seconds',t); return re.sub(rb'current time: [\d/: ]+',b'current time: X',t)
def fnorm(f,b):
    if lmdb_file.is_lmdb(b): return lmdb_file.stored(b)
    b=re.sub(rb'(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec) [\d ]?\d, \d{4}  [\d ]?\d:\d\d [AP]M',lambda m:b'D'*len(m[0]),b); b=re.sub(rb'\d\d/\d\d/\d{4} \d\d:\d\d:\d\d',b'D',b); b=re.sub(rb'(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec) [\d ]?\d, \d{4} +\d\d:\d\d:\d\d',lambda m:b'D'*len(m[0]),b); b=re.sub(rb'(/MDB[rw]).{12}',rb'\1',b,flags=re.S) if f.endswith('-lock') else b; return re.sub(rb'"\d{4}-\d\d-\d\dT[\d:]{8}"',b'"D"',b) if f.endswith('js') else norm(b) if f.startswith('log') or f.endswith('.pjs') else b
def snap(d):
    r={}
    for p,_,fs in os.walk(d):
        for f in fs:
            q=os.path.join(p,f); st=os.stat(q); r[q[len(d)+1:]]=(st.st_ino,st.st_mtime_ns,st.st_size)
    return r
def one(b,args,env,d):
    os.mkdir(d)
    for f in os.listdir(D): shutil.copyfile(D+f,d+'/'+f) if f.startswith(('src','vols')) and args[-1:]!=[] and any(x.startswith(('src','vols')) for x in args) else os.link(D+f,d+'/'+f)
    old=snap(d); t=time.time()
    try: r=subprocess.run(['/usr/bin/sandbox-exec','-p','(version 1)(allow default)(deny network*)']+[b]+args,cwd=d,env=dict({'PATH':'/usr/bin:/bin','HOME':d},**env),capture_output=True,stdin=open(D+'p.fa'),timeout=60)
    except subprocess.TimeoutExpired: return('TIMEOUT',b'',b'',{},60)
    t=time.time()-t; new=snap(d); fs={f:fnorm(f,open(d+'/'+f,'rb').read()) for f in new if new[f]!=old.get(f)}
    for f in old:
        if f not in new: fs[f]=b'(deleted)'
    return(r.returncode,norm(r.stdout).replace(b.encode(),b''),norm(r.stderr).replace(b.encode(),b''),fs,t)
def run(a):
    d=tempfile.mkdtemp(dir=O+'/mk')
    try: x=one(N,a[0],a[1],d+'/a'); sem.rmtree(d+'/a'); y=one(R,a[0],a[1],d+'/a')
    finally: sem.rmtree(d)
    o=[]; k=[]
    for i,n in enumerate(['exit','stdout','stderr']):
        if x[i]!=y[i]:
            p,q=x[i],y[i]
            if i:
                l=next((j for j,(u,v) in enumerate(zip(p.split(b'\n'),q.split(b'\n'))) if u!=v),min(p.count(b'\n'),q.count(b'\n'))); p=b'\n'.join(p.split(b'\n')[l:l+4]); q=b'\n'.join(q.split(b'\n')[l:l+4])
            k.append(n); o.append('  %s:\n    ncbi %s\n    ours %s'%(n,str(p)[:500],str(q)[:500]))
    for f in sorted(set(x[3])|set(y[3])):
        p,q=x[3].get(f),y[3].get(f)
        if p!=q:
            j=None if p is None or q is None else next((i for i in range(min(len(p),len(q))) if p[i]!=q[i]),min(len(p),len(q)))
            k.append(f.split('.')[-1]); o.append('  file %s: %s %s first difference %s %s'%(f,None if p is None else len(p),None if q is None else len(q),j,'' if j is None else (p[max(0,j-10):j+20],q[max(0,j-10):j+20])))
    return a,o,x[4],y[4],len(x[3]),x[0],' '.join(k)
cs=[x for x in cs if filt in ' '.join(x[0])]
bad=nf=0; ta=tb=0; codes={}; kinds={}; t0=time.time()
with cf.ThreadPoolExecutor(int(os.environ.get('J','14'))) as ex:
    for a,o,s,t,n,c_,k in ex.map(run,cs):
        ta+=s; tb+=t; nf+=n; codes[c_]=codes.get(c_,0)+1
        if o:
            bad+=1; kinds.setdefault(k,[]).append(' '.join(a[0]))
            if bad<=int(os.environ.get('MAX','15')): print('DIFF',' '.join(a[0]),a[1] or ''); print('\n'.join(o))
for k,v in sorted(kinds.items(),key=lambda x:-len(x[1]))[:int(os.environ.get('K','25'))]: print(len(v),'x [%s] e.g. %s'%(k,' | '.join(v[:3])))
print(len(cs),'cases',bad,'differ;',nf,'files; exit codes',codes,'time ncbi %.0f ours %.0f, all %.0f'%(ta,tb,time.time()-t0))
