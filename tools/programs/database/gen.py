"""makes $O/bd/db: databases of NCBI's unit tests, those of mk/gen.py, taxonomy files; and $O/bd/ids.json"""
import sys,os,shutil,subprocess,struct,sqlite3,json,random,re
O,repo=sys.argv[1:3]; D=O+'/bd/db'; N=O+'/ncbi-bin/ncbi-blast-2.17.0+/bin/'
U=repo+'/reference/src/ncbi-blast-2.17.0+-src/c++/src/algo/blast/unit_tests/seqdb_reader/data/'
if os.path.isdir(D): shutil.rmtree(D)
os.makedirs(D+'/sub')
for f in os.listdir(U):
    if os.path.isfile(U+f): shutil.copyfile(U+f,D+'/'+f)
for f in os.listdir(O+'/mk/db'):
    if re.match(r'(src|raw|vols|seg|low|dust)',f) and os.path.isfile(O+'/mk/db/'+f): shutil.copyfile(O+'/mk/db/'+f,D+'/'+f)
for f in os.listdir(repo+'/tests/data/seqdb'):
    if not f.endswith('.fa'): shutil.copyfile(repo+'/tests/data/seqdb/'+f,D+'/sub/'+f)
rnd=random.Random(5)
def r(*a): return subprocess.run([N+'blastdbcmd',*a],cwd=D,capture_output=True)
dbs={}
for l in sorted({f.rsplit('.',1)[0]+'|'+{'p':'prot','n':'nucl'}[f.rsplit('.',1)[1][0]] for f in os.listdir(D) if f.endswith(('.pin','.nin','.pal','.nal'))})+['sub/prot|prot','sub/nuc|nucl']:
    n,t=l.split('|'); x=r('-db',n,'-dbtype',t,'-entry','all','-outfmt','%o %a %g %P %T %i')
    rows=[y.split(' ',5) for y in x.stdout.decode('latin1').split('\n') if y]
    rows=[y for y in rows if len(y)==6]
    dbs[l]=rows; print(l,x.returncode,len(rows),x.stderr[:80])
tax=sorted({int(y[4]) for v in dbs.values() for y in v if y[4].lstrip('-').isdigit() and int(y[4])>0}|{1,2,9606,9605,9604,10090,131567}); print(len(tax),'taxids')
have=[t for t in tax if t%7!=3]
data=b'';idx=b''
for i,t in enumerate(have):
    idx+=struct.pack('>II',t,len(data)); data+=('Species number%d'%t+'\t'+('common %d'%t if t%3 else '')+'\t'+rnd.choice(['primates','bacteria','-','unclassified','rodents'])+'\t'+rnd.choice('AVBE-')).encode()
open(D+'/taxdb.bti','wb').write(struct.pack('>6I',0x8739,len(have),0,0,0,0)+idx); open(D+'/taxdb.btd','wb').write(data)
c=sqlite3.connect(D+'/taxonomy4blast.sqlite3'); c.execute('CREATE TABLE TaxidInfo(taxid INTEGER PRIMARY KEY, parent INTEGER)'); c.execute('CREATE INDEX TaxidInfoCompositeIdx_parent ON TaxidInfo(parent,taxid)')
for i,t in enumerate(tax): c.execute('INSERT INTO TaxidInfo VALUES(?,?)',(t,0 if t<2 else tax[rnd.randrange(max(1,i//3+1))]))
c.commit(); c.close()
json.dump({'dbs':dbs,'tax':tax},open(O+'/bd/ids.json','w'))
