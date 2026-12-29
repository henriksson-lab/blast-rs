"""makes archives with NCBI's build in prog/arch"""
import subprocess,sys,os,concurrent.futures as cf
O,N=sys.argv[1:3]; D=O+'/prog/'; A=D+'arch/'; os.makedirs(A,exist_ok=True)
c={ 'p':'blastp -query @qp.fa -db @pdb','pseg':'blastp -query @qp.fa -db @pdb -seg yes -lcase_masking','ps':'blastp -query @qp.fa -subject @sp.fa','p2':'blastp -query @qpe.fa -db @pdb','pdef':'blastp -query @qp.fa -db @pdb -parse_deflines -show_gis',
 'pnone':'blastp -query @q0.fa -db @pdb -evalue 1e-300','pung':'blastp -query @qp.fa -db @pdb -ungapped -comp_based_stats F','psw':'blastp -query @qp.fa -db @pdb -use_sw_tback','pfast':'blastp -task blastp-fast -query @qp.fa -db @pdb','ploc':'blastp -query @qp.fa -db @pdb -query_loc 11-60','ppids':'blastp -query @qp.fa -db @pdb -seqidlist @pids.txt',
 'ptax':'blastp -query @qp.fa -db @pdb -taxidlist @tax.txt','pntax':'blastp -query @qp.fa -db @pdb -negative_taxidlist @tax.txt',
 'n':'blastn -query @qn.fa -db @ndb','nn':'blastn -task blastn -query @qn.fa -db @ndb','ndc':'blastn -task dc-megablast -query @qn.fa -db @ndb','ns':'blastn -task blastn -query @qn.fa -subject @sn.fa','ne':'blastn -task blastn -query @qne.fa -db @ndb','nlc':'blastn -task blastn -query @qn.fa -db @ndb -lcase_masking -dust yes','nmin':'blastn -task blastn -query @qn.fa -db @ndb -strand minus',
 'x':'blastx -query @qn.fa -db @pdb','xs':'blastx -query @qn.fa -subject @sp.fa','xg':'blastx -query @qn.fa -db @pdb -query_gencode 4 -seg yes','t':'tblastn -query @qp.fa -db @ndb','ts':'tblastn -query @qp.fa -subject @sn.fa','tx':'tblastx -query @qn.fa -db @ndb','txs':'tblastx -query @qn.fa -subject @sn.fa',
 'rp':'rpsblast -query @qp.fa -db @rps','rn':'rpstblastn -query @qn.fa -db @rps','psi1':'psiblast -query @qp.fa -db @pdb -num_iterations 1','psi2':'psiblast -query @qp.fa -db @pdb -num_iterations 2','psip':'psiblast -in_pssm @p.asn -db @pdb','d':'deltablast -query @qp.fa -db @pdb -rpsdb @delta','perr':'blastp -query @qp.fa -db @nosuchdb','pbat':'blastp -query @qp.fa -db @pdb','nbat':'blastn -task blastn -query @qn.fa -db @ndb'}
def one(k):
    v=c[k].replace('@',D).split(); e={'PATH':'/usr/bin','HOME':O}
    if k.endswith('bat'): e['BATCH_SIZE']='60'
    r=subprocess.run([N+'/'+v[0]]+v[1:]+['-outfmt','11','-out',A+k+'.asn'],env=e,capture_output=True)
    f=A+k+'.asn'; return k,r.returncode,os.path.getsize(f) if os.path.exists(f) else -1,open(f,'rb').read().count(b'::=') if os.path.exists(f) else 0,r.stderr[-80:]
with cf.ThreadPoolExecutor(8) as ex:
    for r in ex.map(one,sorted(c)): print(*r)
d=open(A+'p.asn','rb').read(); open(A+'trunc.asn','wb').write(d[:len(d)//2]); open(A+'bad.asn','wb').write(b'hello\nworld\n'); open(A+'empty.asn','wb').write(b''); open(A+'two.asn','wb').write(d+open(A+'psi2.asn','rb').read()); open(A+'err2.asn','wb').write((open(A+'perr.asn','rb').read() if os.path.exists(A+'perr.asn') else b'')+d)
