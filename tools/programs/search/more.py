"""usage: more.py WORK REPO: files for the sets `strat`, `vols` and `misc_` of cases.py: search strategies by NCBI's programs, databases of many
volumes, titles that are not ASCII, long queries"""
import os,random,subprocess,sys,concurrent.futures as cf
O,repo=sys.argv[1:3]; N=O+'/ncbi-bin/ncbi-blast-2.17.0+/bin/'; D=O+'/prog/'; M=D+'more/'; os.makedirs(M,exist_ok=True); r=random.Random(11)
def run(*a): subprocess.run(['/usr/bin/sandbox-exec','-p','(version 1)(allow default)(deny network*)',N+a[0],*a[1:]],cwd=M,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
P={'blastp':('qp','pdb','sp'),'blastn':('qn','ndb','sn'),'blastx':('qn','pdb','sp'),'tblastn':('qp','ndb','sn'),'tblastx':('qn1','ndb','sn'),'psiblast':('qp1','pdb','sp'),'rpsblast':('qp','rps',None),'rpstblastn':('qnr','rps',None),'deltablast':('qp1','pdb','sp')}
X=['','-evalue 0.01 -word_size W -max_target_seqs 7','-seg_or_dust yes -lcase_masking','-query_loc 5-150 -num_threads 2','-dbsize 1000000 -searchsp 5000000','IDS','-soft_masking true -max_hsps 2 -qcov_hsp_perc 10','-gapopen 9 -gapextend 2','SUBJ','TASK']
jobs=[]
for p,(q,db,sub) in P.items():
    for i,x in enumerate(X):
        w='-query ../%s.fa -db %s '%(q,D+db)
        if x=='SUBJ':
            if not sub: continue
            w='-query ../%s.fa -subject ../%s.fa '%(q,sub); x=''
        x=x.replace('IDS','-taxids 9606').replace('TASK',{'blastp':'-task blastp-short','blastn':'-task blastn','tblastn':'-task tblastn-fast','blastx':'-task blastx-fast'}.get(p,'-sum_stats false'))
        x=x.replace('-word_size W','-word_size 11' if p=='blastn' else '-word_size 3').replace('-seg_or_dust','-dust' if p=='blastn' else '-seg')
        jobs.append([p,*(w+x).split(),'-export_search_strategy',M+'%s_%d.st'%(p,i)]+(['-rpsdb',D+'delta'] if p=='deltablast' else []))
with cf.ThreadPoolExecutor(10) as ex: list(ex.map(lambda a: run(*a),jobs))
# titles in UTF-8, Latin 1 and with control characters
T=['caf\u00e9 na\u00efve \u03b2-lactamase'.encode(),'\u00e9t\u00e9'.encode('latin1'),b'tab\there',b'a\x01gi|5|gb|AAA00005.1| second title',b'quote " \' & < > \\ end','\u65e5\u672c\u8a9e'.encode(),b'',b'x'*400]
for f,n,t in (('p.fa','tp','prot'),('n.fa','tn','nucl')):
    rec=(b'\n'+open(D+f,'rb').read()).split(b'\n>')[1:]; o=b''
    for i,x in enumerate(rec):
        h,s=x.split(b'\n',1); o+=b'>'+h.split()[0]+b' '+T[i%len(T)]+b'\n'+s.rstrip()+b'\n'
    open(M+n+'.fa','wb').write(o); open(M+n+'q.fa','wb').write(b'\n>'.join(o.split(b'\n>')[:6])+b'\n')
    run('makeblastdb','-in',n+'.fa','-dbtype',t,'-out',n,'-title','titles \u00e9'); run('makeblastdb','-in',n+'.fa','-dbtype',t,'-parse_seqids','-out',n+'i')
# many volumes
for f,n,t in (('p.fa','vp','prot'),('n.fa','vn','nucl')):
    for x in ([],['-parse_seqids']): run('makeblastdb','-in',D+f,'-dbtype',t,'-out',n+('i' if x else ''),'-max_file_sz','20KB',*x)
# long queries, which the programs split
seq=lambda f: ''.join(x.strip() for x in open(D+f) if x[:1]!='>')
ps=seq('p.fa'); ns=seq('n.fa')
open(M+'lp.fa','w').write('>long protein\n'+ps[:25000]+'\n>short\n'+ps[300:600]+'\n'); open(M+'ln.fa','w').write('>long nucleotide\n'+(ns*9)[:1200000]+'\n>short\n'+ns[900:1900]+'\n'); open(M+'mn.fa','w').write('>medium nucleotide\n'+ns[:30000]+'\n')
open(M+'idsp','w').write('NP_000002.1\nseq6\ngb|AAA10007.1|\nlcl|seq1\n'); open(M+'idsn','w').write('NM_000002.1\nseq6\nAB010007.1\n')
print(len(os.listdir(M)),'files')
