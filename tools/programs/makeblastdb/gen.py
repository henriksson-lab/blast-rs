"""makes the input files for mk.py"""
import sys,random,subprocess,gzip,bz2,zlib,re
O,repo=sys.argv[1:3]; D=O+'/mk/db/'; B=O+'/ncbi-bin/ncbi-blast-2.17.0+/bin/'; T=repo+'/target/cxx/c++/ReleaseMT/bin/datatool'
C=repo+'/reference/src/ncbi-blast-2.17.0+-src/c++/src/objects/'
r=random.Random(11); AA='ACDEFGHIKLMNPQRSTVWY'
w=lambda f,s:open(D+f,'wb').write(s if isinstance(s,bytes) else s.encode('latin-1'))
p=open(O+'/prog/p.fa','rb').read(); n=open(O+'/prog/n.fa','rb').read()
w('p.fa',p); w('n.fa',n); w('p.fa.gz',gzip.compress(p)); w('p.fa.bz2',bz2.compress(p)); w('n.fa.GZ',gzip.compress(n[:90000])+gzip.compress(n[90000:])); w('two.bz2',bz2.compress(p[:40000])+bz2.compress(p[40000:]))
w('zl.gz',zlib.compress(p)); w('plain.gz',p); w('trunc.gz',gzip.compress(p)[:20000]); w('trash.gz',gzip.compress(p)+b'garbage after it'); w('small.gz',gzip.compress(b'>a\nMKVLAAGHTRE\n')); w('p.zst',p)
prot=lambda n:''.join(r.choices(AA,k=n)); nuc=lambda n,a='ACGT':''.join(r.choices(a,k=n))
ids=['gi|129295|sp|P01013|OVAX_CHICK','gi|5524211|gb|AAD44166.1|','pdb|1ABC|A','pdb|2XYZ|aa','1TUP_B','P01013.1','NP_000537.3','sp|P04637.4|P53_HUMAN','tr|A0A024R161|A0A024R161_HUMAN','lcl|my local','pir||A01234','prf||123456A','gnl|BL_ORD_ID|5','gnl|CDD|12345','ref|XP_123456789.1|','bbs|1234','gi|99','just_a_name','name|with|bars','12345','AB123456.1','gb|AAA12345.2|LOC1','emb|CAA12345.1|','dbj|BAA12345.1|','tpg|DAA12345.1|','pat|US|1234567|3','WP_000000001.1','name,comma','x'*50,'y'*49,'z:1-20','ref|NP_000002.1|','gpp|GPP_1','nat|AT_1','gi|4294967296|gb|AAA99999.1|','lcl|dup1','GP:1','a#b','a=b','(par)','n~t']
w('pids.fa',''.join('>%s title %d of [Homo sapiens]\n%s\n'%(x,i,prot(r.randint(5,90))) for i,x in enumerate(ids)))
nids=['gi|568815597|ref|NC_000001.11|','NM_000546.6','gb|U12345.1|','AC123456.7','lcl|n1','gnl|ti|123456','gnl|SRA|SRR000001.1.1','pdb|1ABC|A','NZ_ABCD01000001.1','ABCD01000001.1','gnl|asm|GCF_1:1','contig_1','gi|12','ENST00000269305','chr1','1','emb|AL123456.3|','dbj|AP000001.1|']
w('nids.fa',''.join('>%s title %d\n%s\n'%(x,i,nuc(r.randint(5,300))) for i,x in enumerate(nids)))
w('wrong.fa','>AB123456.1 nucleotide acc\n%s\n>NP_000537.3 fine\n%s\n>NM_000546.6 x\n%s\n'%(prot(40),prot(50),prot(60)))
w('wrongn.fa','>AAA12345.1 protein acc\n%s\n>NP_000537.3 p\n%s\n>NM_000546.6 x\n%s\n'%(nuc(40),nuc(50),nuc(60)))
w('dup.fa','>lcl|a one\nMKVA\n>lcl|a two\nMKVAA\n>lcl|b\nMKL\n'); w('ctla','>lcl|a1 first\x01lcl|a2 second > no\x01gb|AAA00001.1| third\nMKVAMMKLL\n>ref|NP_000001.1| x\x01sp|P00001|A_B y\nMKLLP\n')
w('amb.fa',''.join('>s%d\n%s\n'%(i,s) for i,s in enumerate([nuc(100)+'N'*500+nuc(33),nuc(300,'ACGTN'),nuc(200,'ACGTRYKMSWBDHVN'),'N'*50,'n'*17,nuc(4097)+'R'+nuc(3),nuc(1),nuc(2),nuc(3),nuc(4),'R','acgtn'*20,nuc(50)+'-'*10+nuc(20),nuc(20)+'\n>?50\n'+nuc(20),nuc(20)+'\n>?unk100\n'+nuc(33),nuc(99)+'X'+nuc(3),nuc(30)+'U'*4,'N'*300000,nuc(70000,'ACGTTTTTTTTTTTN')])))
w('bign.fa',''.join('>b%d\n%s\n'%(i,nuc(r.randint(20000,60000)) + ('N'*r.randint(0,30))) for i in range(30)))
w('aa.fa',''.join('>s%d\n%s\n'%(i,s) for i,s in enumerate(['ABCDEFGHIKLMNPQRSTVWXYZUOJ*-','mkvlaa','MK VL\tAA\nMK','MKV*','M','****','XXXXX','MKV123LLA','MKV@#!LL','MK-VL','MKVLA.LL'])))
w('noseq.fa','>a\n>b title\nMKV\n>c\n\n>d\nMKL\n>e'); w('empty.fa',''); w('blank.fa','\n\n'); w('text.fa','hello world, this is not FASTA. 1234 5678 %%%%\n'); w('noid.fa','>\nMKV\n> space title\nMKL\n>x\nMKM\n'); w('noheader.fa','MKVLAAGH\nMKK\n')
w('crlf.fa',p[:5000].replace(b'\n',b'\r\n')); w('cr.fa',p[:5000].replace(b'\n',b'\r')); w('comm.fa',b'#comment\n;other\n'+p[:3000]); w('ncomm.fa',b'# c\n'*5000+p[:3000]); w('eight.fa',b'>a caf\xc3\xa9 title\nMKV\n>b\xe9 x\nMKL\n'); w('long.fa','>'+'i'*60+' x\nMKV\n>ok '+'t'*5000+'\nMKL\n'); w('mods.fa','>a [organism=Homo sapiens] [gcode=2] t\nMKV\n'); w('html.fa','>a &lt;b&gt; <i>t</i>  two  spaces \nMKV\n'); w('nucinprot.fa',nuc(0)+'>a\n'+nuc(500)+'\n'); w('has space.fa','>a\nMKV\n'); w('one.fa','>a one\nMKVLAAGHTRE\n'); w('onen.fa','>a one\nACGTACGTTAGN\n')
pid=re.findall(rb'^>(\S+)',p,re.M); nid=re.findall(rb'^>(\S+)',n,re.M)
w('p.map',b''.join(i+b' %d\n'%(9606+k%7) for k,i in enumerate(pid[:150]))); w('p2.map',b''.join(i.split(b'|')[1]+b'\t%d\n'%(562+k%3) for k,i in enumerate(pid))); w('n.map',b''.join(i+b' %d\n'%(9606+k%50) for k,i in enumerate(nid))); w('none.map','nosuch 5\n'); w('bad.map','lcl|seq1\nlcl|seq6 x\n'); w('bad2.map','lcl|seq1 9606\n\nlcl|seq6 10090 7\n'); w('multi.map','lcl|seq1 1\nlcl|seq1 2\nlcl|seq6 0\n'); w('ids.map',''.join('%s %d\n'%(x.split(' ')[0],i+1) for i,x in enumerate(ids)))
run=lambda *a:subprocess.run(a,cwd=D,check=True,stdout=subprocess.DEVNULL)
for f,t in(('p','prot'),('n','nucl')):
    run(B+'makeblastdb','-in',f+'.fa','-dbtype',t,'-out','src'+f,'-title','Source','-parse_seqids','-taxid_map',f+'.map'); run(B+'makeblastdb','-in',f+'.fa','-dbtype',t,'-out','raw'+f)

import tempfile,concurrent.futures as cf
def ok(i):
    with tempfile.TemporaryDirectory(dir=O+'/mk') as d:
        open(d+'/t.fa','w').write('>%s title\n%s\n'%(ids[i],AA*2)); q=subprocess.run([B+'makeblastdb','-in','t.fa','-dbtype','prot','-out','t','-parse_seqids'],cwd=d,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL); return q.returncode==0
with cf.ThreadPoolExecutor(8) as ex: acc=list(ex.map(ok,range(len(ids))))
good=[x for x,a in zip(ids,acc) if a and x!='gi|99']
import os
for f in os.listdir(D):
    if f=='t' or f.startswith('t.'): os.remove(D+f)
w('gids.fa',''.join('>%s title %d of [Homo sapiens]\n%s\n'%(x,i,prot(r.randint(5,90))) for i,x in enumerate(good)))
run(B+'makeblastdb','-in','gids.fa','-dbtype','prot','-out','srcids','-parse_seqids','-hash_index'); run(B+'makeblastdb','-in','n.fa','-dbtype','nucl','-out','srcv4','-blastdb_version','4','-parse_seqids')
run(B+'makeblastdb','-in','bign.fa','-dbtype','nucl','-out','vols','-max_file_sz','100KB')
for x,y in(('maskinfo_asn1_bin','b'),('maskinfo_asn1_text','t')):
    run(B+'segmasker','-in','p.fa','-parse_seqids','-outfmt',x,'-out','seg.'+y); run(B+'dustmasker','-in','n.fa','-parse_seqids','-outfmt',x,'-out','dust.'+y); run(B+'segmasker','-in','p.fa','-outfmt',x,'-out','segno.'+y)
w('sids.fa',''.join('>'+x for x in open(D+'gids.fa').read().split('>')[1:] if 'with|bars' not in x)); run(B+'segmasker','-in','sids.fa','-parse_seqids','-outfmt','maskinfo_asn1_bin','-out','segids.b','-hicut','3.4','-locut','3.0'); w('low.fa','>lcl|seq1 x\n'+prot(30)+'mkvlaagh'+prot(40)+'\n>lcl|seq6\n'+prot(80)+'aaaa\n'); run(B+'convert2blastmask','-in','low.fa','-masking_algorithm','repeat','-masking_options','a b, c','-outfmt','maskinfo_asn1_text','-out','low.t')
run(B+'makeblastdb','-in','p.fa','-dbtype','prot','-out','srcm','-parse_seqids','-mask_data','seg.b,seg.t','-mask_id','one,two','-mask_desc','d1,d2'); run(B+'makeblastdb','-in','p.fa','-dbtype','prot','-out','srcm2','-parse_seqids','-mask_data','seg.b')
bs=lambda db,k:subprocess.run([B+'blastdbcmd','-db',db,'-entry','all','-outfmt','%b'],cwd=D,check=True,stdout=subprocess.PIPE).stdout.decode()
def ent(db): return [x for x in re.split(r'(?m)^Bioseq ::= ',bs(db,0)) if x.strip()]
P=ent('srcp')[:12]; N=ent('srcn')[30:42]
seq=lambda x:'seq '+x.strip()
w('set.asn','Seq-entry ::= set {\n seq-set {\n'+',\n'.join(map(seq,P+N))+'}}\n'); w('bset.asn','Bioseq-set ::= {\n seq-set {\n'+',\n'.join(map(seq,N+P))+'}}\n'); w('one.asn','Seq-entry ::= '+seq(P[0])+'\n'); w('three.asn',''.join('Seq-entry ::= '+seq(x)+'\n' for x in P[:3])+'\n\n'); w('cutt.asn',('Seq-entry ::= '+seq(P[0]))[:300])
unv='user { type str "%s", data { } }'
sq=lambda i,mol,dsc,data,ln:'seq { id { %s }, descr { %s }, inst { repr raw, mol %s, length %d, seq-data %s } }'%(i,dsc,mol,ln,data)
org='source { org { taxname "Homo sapiens", db { { db "taxon", tag id 9606 } } } }'; org2='org { taxname "Mus musculus", db { { db "taxon", tag id 10090 } } }'
S=lambda cls,d,b:'set { %s %s seq-set { %s } }'%('class %s,'%cls if cls else '','descr { %s },'%d if d else '',', '.join(b))
q1=sq('local str "n1", general { db "x", tag id 5 }','dna','title "nucleotide, title; "','iupacna "ACGTNNACGRACGT"',14); q2=sq('genbank { accession "AAA00011", version 1 }','aa','title "MAG: protein one."','iupacaa "MKVLAA"',6); q3=sq('local id 77','aa','title "q3", '+unv%'Unverified','ncbieaa "MKVLAAMM"',8); q4=sq('local str "n4"','rna',org,'ncbi2na \'1B1B\'H',8); q5=sq('gi 555, genbank { accession "AB000011", version 1 }','dna','title "a", title "b", '+org2,'ncbi4na \'12481248F0\'H',9)
w('nest.asn','Seq-entry ::= '+S('genbank',org2,[S('nuc-prot',org,[q1,q2]),q3,q4,q5])); w('unv.asn','Seq-entry ::= '+S('genbank',None,[S('nuc-prot',unv%'UNVERIFIED',[q1,q2]),q3,q4,q5]))
w('delta.asn','Seq-entry ::= seq { id { local str "d1" }, descr { title "delta" }, inst { repr delta, mol dna, length 34, ext delta { literal { length 8, seq-data ncbi2na \'1B1B\'H }, literal { length 10 }, loc null NULL, literal { length 4, seq-data ncbi4na \'124F\'H }, literal { length 11, seq-data gap { type unknown } } } } }')
w('delta2.asn','Seq-entry ::= seq { id { local str "d1" }, descr { title "delta" }, inst { repr delta, mol dna, length 12, ext delta { literal { length 8, seq-data ncbi2na \'1B1B\'H }, loc int { from 0, to 3, id local str "x" } } } }'); w('delta3.asn','Seq-entry ::= seq { id { local str "d1" }, descr { title "delta" }, inst { repr delta, mol aa, length 8, ext delta { literal { length 8 } } } }'); w('virt.asn','Seq-entry ::= seq { id { local str "d1" }, descr { title "virtual" }, inst { repr virtual, mol dna, length 12 } }')
mods=','.join(C+x for x in ['seqset/seqset.asn']); allm=' '.join(C+x for x in 'general/general.asn seq/seq.asn seqloc/seqloc.asn seqalign/seqalign.asn seqfeat/seqfeat.asn seqres/seqres.asn seqtable/seqtable.asn seqblock/seqblock.asn pub/pub.asn biblio/biblio.asn medline/medline.asn'.split())
for f,t in(('set','Seq-entry'),('bset','Bioseq-set'),('one','Seq-entry'),('nest','Seq-entry'),('unv','Seq-entry'),('delta','Seq-entry')): run(T,'-i','-m',mods,'-M',allm,'-v',f+'.asn','-t',t,'-e',f+'.bin')
one=open(D+'one.bin','rb').read(); w('three.bin',one*3); w('cut.bin',one[:100]); w('cut2.bin',one+one[:100]); w('onecut.t',open(D+'seg.t','rb').read()[:3000]); w('cut.b',open(D+'seg.b','rb').read()[:500])

import io
w('dupid.asn','Seq-entry ::= '+S(None,None,[q1,q1]))
z=open(D+'set.asn','rb').read(); w('set.asn.gz',gzip.compress(z)); w('set.asn.bz2',bz2.compress(z)); g=gzip.compress(z); w('cutset.asn.gz',g[:len(g)*2//3]); z=open(D+'set.bin','rb').read(); g=gzip.compress(z); w('cutset.bin.gz',g[:len(g)*2//3]); g=bz2.compress(z); w('cutset.bin.bz2',g[:len(g)*2//3])
g=bz2.compress(p); w('cut.bz2',g[:20000]); w('bad.bz2',g[:9000]+b'xxxx'+g[9004:]); g=gzip.compress(p); w('bad.gz',g[:20000]+b'xxxxxxxx'+g[20008:]); w('e.gz',gzip.compress(b'')); w('e.bz2',bz2.compress(b''))
b=io.BytesIO(); q=gzip.GzipFile('a name.fa','wb',9,b,0); q.write(p); q.close(); w('name.gz',b.getvalue())
