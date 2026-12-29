"""usage: speed.py WORK REPO [filter]: cycles and instructions of NCBI's released programs and ours (`cargo build --release --features cli`),
one thread. Needs WORK/sp/{sp,chr21}.fa (Swiss-Prot, human chromosome 21). Runs of the two alternate, the best counts.
env: J at the same time (3), K runs of each (3), N other directory of NCBI's programs."""
import os,re,subprocess,sys,concurrent.futures as cf,hashlib,tempfile
O,repo=sys.argv[1:3]; filt=sys.argv[3] if len(sys.argv)>3 else ''; D=O+'/sp/'
N=os.environ.get('N',O+'/ncbi-bin/ncbi-blast-2.17.0+/bin'); B=repo+'/target/release/blast-rs'; J=int(os.environ.get('J',3)); K=int(os.environ.get('K',3))
def records(f): return [('>'+r).rstrip('\n')+'\n' for r in open(D+f).read()[1:].split('\n>')]
def make():
    """databases and queries"""
    r=records('sp.fa'); step=len(r)//30000
    open(D+'part.fa','w').write(''.join(r[::step])); q=[x for x in r[1000::len(r)//40] if 200<len(x)<900][:30]
    open(D+'q1.fa','w').write(q[3]); open(D+'q5.fa','w').write(''.join(q[5:10])); open(D+'q30.fa','w').write(''.join(q))
    s=''.join(open(D+'chr21.fa').read().split('\n')[1:]); w=lambda n,x: '>%s\n'%n+'\n'.join(x[i:i+80] for i in range(0,len(x),80))+'\n'
    open(D+'c5.fa','w').write(w('chr21_part',s[25000000:30000000])); open(D+'c20.fa','w').write(w('chr21_part',s[20000000:40000000]))
    open(D+'n1.fa','w').write(w('n1',s[31000000:31003000])); open(D+'n50.fa','w').write(''.join(w('g%d'%i,s[20000000+i*400000:20000000+i*400000+1500]) for i in range(50)))
    for a in (['-in','sp.fa','-dbtype','prot','-out','sp'],['-in','part.fa','-dbtype','prot','-out','part','-parse_seqids'],['-in','chr21.fa','-dbtype','nucl','-out','chr21'],['-in','c5.fa','-dbtype','nucl','-out','c5']):
        subprocess.run([N+'/makeblastdb',*a],cwd=D,check=True,stdout=subprocess.DEVNULL)
C={ # name: arguments
'blastp':'blastp -query q1.fa -db sp','blastp 5 queries':'blastp -query q5.fa -db part','blastp-fast':'blastp -task blastp-fast -query q5.fa -db sp','blastp no composition':'blastp -query q1.fa -db sp -comp_based_stats 0',
'blastp tabular':'blastp -query q30.fa -db part -outfmt 6','blastx':'blastx -query n1.fa -db part','tblastn':'tblastn -query q1.fa -db c5','tblastx':'tblastx -query n1.fa -db c5','psiblast':'psiblast -query q1.fa -db part -num_iterations 3',
'megablast':'blastn -query n50.fa -db chr21','blastn':'blastn -task blastn -query n1.fa -db chr21','dc-megablast':'blastn -task dc-megablast -query n1.fa -db chr21','blastn-short':'blastn -task blastn-short -query n1.fa -db c5',
'makeblastdb prot':'makeblastdb -in sp.fa -dbtype prot -out OUT','makeblastdb ids':'makeblastdb -in part.fa -dbtype prot -parse_seqids -out OUT','makeblastdb nucl':'makeblastdb -in chr21.fa -dbtype nucl -out OUT',
'blastdbcmd fasta':'blastdbcmd -db sp -entry all','blastdbcmd outfmt':'blastdbcmd -db part -entry all -outfmt %a_%l_%t',
'dustmasker':'dustmasker -in c20.fa','segmasker':'segmasker -in part.fa','windowmasker counts':'windowmasker -mk_counts -in c5.fa -out OUT','windowmasker mask':'windowmasker -ustat c5.wm -in c20.fa',
}
def run(cmd,exe):
    with tempfile.TemporaryDirectory(dir=D) as t:
        a=cmd.replace('OUT',t+'/x').split(); a=[N+'/'+a[0],*a[1:]] if exe=='ncbi' else [B,*a]
        out=open(t+'/out','w+b'); r=subprocess.run(['/usr/bin/time','-l',*a],cwd=D,stdout=out,stderr=subprocess.PIPE)
        e=r.stderr.decode(errors='replace'); g=lambda x: int(re.search(r'(\d+)\s+'+x,e).group(1))
        if r.returncode: print('exit',r.returncode,a,e[:300])
        out.seek(0); return g('cycles elapsed'),g('instructions retired'),g('maximum resident'),hashlib.md5(out.read()).hexdigest()
def case(n):
    x,y=[],[]
    for i in range(K):
        for l,e in ((x,'ncbi'),(y,'ours'))[::1 if i%2 else -1]: l.append(run(C[n],e))
    m=lambda l,j: min(v[j] for v in l)
    return n,m(x,0),m(y,0),m(x,1),m(y,1),m(x,2),m(y,2),x[0][3]==y[0][3]
if __name__=='__main__':
    if not os.path.exists(D+'c5.nsq'): make()
    if not os.path.exists(D+'c5.wm'): subprocess.run([N+'/windowmasker','-mk_counts','-in','c5.fa','-out','c5.wm'],cwd=D)
    print('%-24s %9s %9s %7s %7s %7s  output'%('','NCBI Gc','ours Gc','cycles','instr','memory'))
    with cf.ThreadPoolExecutor(J) as ex:
        for n,a,b,c,d,e,f,same in ex.map(case,[n for n in C if filt in n]): print('%-24s %9.2f %9.2f %7.2f %7.2f %7.2f  %s'%(n,a/1e9,b/1e9,b/a,d/c,f/e,'same' if same else 'differs'),flush=True)
