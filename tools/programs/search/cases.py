import os,sys

O_=sys.argv[1]+'/prog/'
P={'blastp':('@qp.fa','@pdb'),'blastn':('@qn.fa','@ndb'),'blastx':('@qn.fa','@pdb'),'tblastn':('@qp.fa','@ndb'),'tblastx':('@qn1.fa','@ndb'),
   'psiblast':('@qp.fa','@pdb'),'rpsblast':('@qp.fa','@rps'),'rpstblastn':('@qnr.fa','@rps'),'deltablast':('@qp1.fa','@pdb')}
def cases(w):
    progs=['blastp','blastn','blastx','tblastn','tblastx']
    c=[]
    if w=='fmt':
        for p in progs:
            q,d=P[p]; b=f'-query {q} -db {d} '
            for f in range(0,20): c.append((p,b+f'-outfmt {f}'+(' -out o' if f in(13,14) else '')))
            c.append((p,b+'-outfmt 0 -html')); c.append((p,b+'-outfmt 0 -show_gis -parse_deflines'))
            c.append((p,b+'-outfmt 7 -parse_deflines'))

    J=lambda b,x: (b.strip()+' '+x[0]).replace(' ','~')+'~'+x[1]   # an option whose value has spaces
    S={'blastp':'@sp.fa','blastx':'@sp.fa','blastn':'@sn.fa','tblastn':'@sn.fa','tblastx':'@sn.fa'}
    S={k:'@s'+('p' if k in('blastp','blastx') else 'n')+'.fa' for k in S}
    R={k:'@'+('p' if k in('blastp','blastx') else 'n')+'raw' for k in S}
    L={k:'@'+('p' if k in('blastp','blastx') else 'n')+'ids.txt' for k in S}
    if w=='out':
        F='qseqid qgi qacc qaccver qlen sseqid sallseqid sgi sallgi sacc saccver sallacc slen qstart qend sstart send qseq sseq evalue bitscore score length pident nident mismatch positive gapopen gaps ppos frames qframe sframe btop staxid ssciname scomname sblastname sskingdom staxids sscinames scomnames sblastnames sskingdoms stitle salltitles sstrand qcovs qcovhsp qcovus'
        for p in progs:
            q,d=P[p]; b=f'-query {q} -db {d} '
            for f in (6,7,10):
                c.append((p,J(b+'-max_target_seqs 9',('-outfmt',f'{f} {F}'))))
                c.append((p,J(b,('-outfmt',f'{f} std qcovs stitle')))); c.append((p,J(b,('-outfmt',f'{f} delim=@ qseqid sseqid evalue'))))
                c.append((p,J(b+'-parse_deflines -show_gis',('-outfmt',f'{f} qseqid qacc sseqid sallseqid sacc btop'))))
            c.append((p,J(b,('-outfmt','6 delim=| std')))); c.append((p,J(b,('-outfmt','6 bogus qseqid')))); c.append((p,J(b,('-outfmt','6 bogus')))); c.append((p,J(b,('-outfmt','17 SQ'))));c.append((p,J(b,('-outfmt','17 SR'))));c.append((p,J(b,('-outfmt','0 qseqid'))))
            for x in ('-num_descriptions 3 -num_alignments 2','-num_descriptions 0','-num_alignments 0','-num_descriptions 0 -num_alignments 0','-line_length 37','-line_length 91 -html','-max_target_seqs 3','-max_target_seqs 7 -outfmt 6','-num_alignments 2 -num_descriptions 5 -html',
                      '-sorthits 0 -sorthsps 0','-sorthits 1','-sorthits 2','-sorthits 3','-sorthits 4','-sorthsps 1','-sorthsps 2','-sorthsps 3','-sorthsps 4','-sorthits 3 -html','-sorthits 1 -outfmt 6','-num_descriptions 3 -outfmt 6','-html -outfmt 7','-html -outfmt 1','-html -outfmt 3 -show_gis','-line_length 30 -outfmt 2','-show_gis -outfmt 6','-parse_deflines -outfmt 17','-parse_deflines -outfmt 5','-parse_deflines -outfmt 11','-parse_deflines -html -outfmt 0'):
                c.append((p,b+x))
            for f in (0,2,5,6,7,11,15): c.append((p,f'-query {q} -subject {S[p]} -outfmt {f}')); c.append((p,f'-query {q} -subject {S[p]} -parse_deflines -outfmt {f}')); c.append((p,f'-query {q} -db {R[p]} -outfmt {f}'))
    if w in('idx','idxa','idxb'):
        X='@../idx/ix/'; Q='-query @../idx/db/q.fa '
        for d,dbs in (('none',['small']),('new',['small','big','mid','vols','both']),('legacy',['small','big','vols']),('split',['mid','big']),('ws',['small','big','mid']),('old',['small','big','mid']),('part0',['vols']),('part1',['vols']),('partl',['vols']),('bad',['small','big','mid']),('mask',['small','big'])):
            for db in dbs:
                b=Q+f'-db {X}{d}/{db} -use_index true -outfmt 7 '
                for x in ('','-num_threads 4','-task blastn','-word_size 40','-word_size 16','-word_size 12','-window_size 40','-num_threads 4 -mt_mode 1','-num_threads 3 -mt_mode 2'): c.append(('blastn',b+x))
                c.append(('blastn',b.replace('q.fa','q1.fa')+'-num_threads 3 -window_size 50'))
                c.append(('blastn',b,{'CHUNK_SIZE':'10000','BATCH_SIZE':'100000'})); c.append(('blastn',b+'-num_threads 3',{'CHUNK_SIZE':'10000','BATCH_SIZE':'20000'}))
        b=Q+f'-db {X}new/small -outfmt 7 '
        for i in ('small','big','nosuch','small,x,0,0','mid,x,1','small~big',''):
            for d in ('old','split','new'):
                n='~'.join(X+d+'/'+t for t in i.split('~')).replace('~',' ') if i else ''
                c.append(('blastn',(b.replace('new/',d+'/')+'-use_index true -index_name').strip().replace(' ','~')+'~'+n))
        for x in ('-use_index false','-use_index true -task dc-megablast','-use_index true -task blastn-short','-use_index true -strand minus','-use_index true -strand plus','-use_index true -dust no','-use_index true -lcase_masking -query @../idx/db/small.fa','-use_index true -soft_masking false','-use_index true -ungapped','-use_index true -perc_identity 95 -outfmt 0','-use_index true -max_target_seqs 3 -outfmt 5','-use_index true -no_greedy','-use_index true -off_diagonal_range 5 -window_size 40','-use_index true -db_soft_mask 11','-use_index true -db_hard_mask 40','-use_index true -outfmt 11','-use_index true -culling_limit 1','-use_index true -min_raw_gapped_score 100'):
            a=b.replace(Q,'') if '-query' in x else b
            if '-outfmt' in x: a=a.replace('-outfmt 7 ','')
            for d in ('new/small','old/small','new/big'): c.append(('blastn',a.replace('new/small',d)+x))
        c.append(('blastn',Q+'-subject @../idx/db/small.fa -use_index true -outfmt 7'))
        c=[x for x in c if 'ix/bad/mid' not in x[1] or len(x)==2 and x[1].endswith(('-outfmt 7 ','-word_size 40'))]
        for d in ('vols','both','mid'):
            for x in ('-mt_mode 1 -num_threads 2','-mt_mode 1 -num_threads 4 -outfmt 11','-mt_mode 1 -num_threads 4 -outfmt 0 -num_alignments 3','-mt_mode 2 -num_threads 4 -outfmt 6','-num_threads 3 -outfmt 5 -max_target_seqs 4','-mt_mode 1 -num_threads 3 -max_target_seqs 5 -outfmt 7'): c.append(('blastn',Q+f'-db {X}none/{d} '+x))
        for a,b_ in (('small big','small big'),('big small','small big'),('small big','big small')):
            f=lambda z:' '.join(X+'old/'+t for t in z.split())
            for x in ('','~-num_threads~4','~-window_size~40'): c.append(('blastn',Q.strip().replace(' ','~')+'~-outfmt~7~-use_index~true'+x+'~-db~'+f(a)+'~-index_name~'+f(b_)))
        c=c[::2] if w=='idxa' else c[1::2] if w=='idxb' else c
    if w=='opt':
        for p in progs:
            q,d=P[p]; b=f'-query {q} -db {d} '; i=L[p]
            for x in ('-evalue 1e-5','-evalue 100 -outfmt 6','-query_loc 11-60','-query_loc 11-60 -outfmt 7','-strand minus','-strand plus','-num_threads 4','-num_threads 3 -mt_mode 1','-num_threads 3 -mt_mode 2','-num_threads 4 -mt_mode 1 -outfmt 11','-num_threads 3 -mt_mode 1 -outfmt 15','-mt_mode 1',
                      '-window_size 0','-window_size 20','-ungapped','-ungapped -comp_based_stats F','-comp_based_stats 0','-comp_based_stats 1','-comp_based_stats 3','-xdrop_ungap 10','-xdrop_gap 10 -xdrop_gap_final 12','-word_size 3','-word_size 11','-word_size 5 -threshold 20','-threshold 15',
                      '-matrix BLOSUM45','-matrix PAM30','-matrix BLOSUM80 -gapopen 9 -gapextend 2','-matrix NOSUCH','-gapopen 7 -gapextend 7','-gapopen 5 -gapextend 2','-seg yes','-seg no','-seg~10 2.0 2.4','-dust no','-dust~20 64 1','-soft_masking true','-soft_masking false','-lcase_masking','-lcase_masking -soft_masking true -seg yes','-lcase_masking -outfmt 11',
                      f'-seqidlist {i}',f'-negative_seqidlist {i}',f'-seqidlist {i} -outfmt 0',f'-seqidlist {i} -outfmt 5','-taxids 9606','-taxids 10090','-negative_taxids 9606','-taxidlist @tax.txt','-taxidlist @tax2.txt','-negative_taxidlist @tax2.txt -no_taxid_expansion','-taxids 9606 -no_taxid_expansion','-gilist @tax.txt','-negative_gilist @tax.txt',
                      '-qcov_hsp_perc 50','-max_hsps 1','-culling_limit 1','-best_hit_overhang 0.1 -best_hit_score_edge 0.1','-subject_besthit','-perc_identity 90','-dbsize 1000000','-searchsp 5000000','-dbsize 1000000 -outfmt 5','-use_sw_tback','-task blastn','-task blastn-short','-task dc-megablast','-task megablast -no_greedy','-task blastp-fast','-task blastp-short -evalue 100','-task blastx-fast','-task tblastn-fast',
                      '-task dc-megablast -template_type optimal -template_length 21','-penalty -3 -reward 1 -gapopen 5 -gapextend 2','-penalty -1 -reward 5','-off_diagonal_range 5','-min_raw_gapped_score 40','-query_gencode 4','-db_gencode 2','-query_gencode 2 -outfmt 5','-max_intron_length 200','-sum_stats false','-sum_stats true -max_intron_length 100','-db_soft_mask 30','-db_hard_mask 30','-use_index true','-window_masker_taxid 9606','-window_masker_db nosuch','-filtering_db nosuch',
                      '-export_search_strategy st','-export_search_strategy st -outfmt 6 -evalue 0.01','-subject_loc 5-90'):
                c.append((p,(b.replace(' ','~')+(x if '~' in x else x.replace(' ','~')))))
            c.append((p,f'-query {q} -subject {S[p]} -subject_loc 20-200 -outfmt 6')); c.append((p,f'-query {q} -subject {S[p]} -subject_loc 20-200')); c.append((p,f'-query {q} -subject {S[p]} -num_threads 3')); c.append((p,f'-query {q} -subject {S[p]} -lcase_masking')); c.append((p,f'-query {q} -subject {S[p]} -export_search_strategy st'))
        for x in ('','-outfmt 6','-outfmt 11','-outfmt 0 -num_iterations 1'): c.append(('tblastn','-in_pssm @p.asn -db @ndb '+x)); 
        c.append(('tblastn','-in_pssm @p.asn -query @qp1.fa -db @ndb')); c.append(('tblastn','-in_pssm @p.asn -subject @sn.fa'))
    if w in('rps','psi','delta'):
        P2={'rps':('rpsblast','rpstblastn'),'psi':('psiblast',),'delta':('deltablast',)}[w]
        for p in P2:
            q,d=P[p]; r=' -rpsdb @delta' if p=='deltablast' else ''
            if w=='delta': q='@qp.fa'
            b=f'-query {q} -db {d}{r} '; one=b.replace('qp.fa','qp1.fa').replace('qn.fa','qn1.fa')
            for f in list(range(0,20)): c.append((p,b+f'-outfmt {f}'+(' -out o' if f in(13,14) else '')))
            for x in ('-html','-show_gis -parse_deflines','-outfmt 7 -parse_deflines','-evalue 1e-20','-query_loc 1-70','-query_loc 11-90 -outfmt 6','-num_threads 3','-num_threads 3 -mt_mode 1','-num_threads 3 -mt_mode 1 -outfmt 11','-num_threads 2 -mt_mode 1 -outfmt 6','-window_size 0','-ungapped','-ungapped -comp_based_stats F','-comp_based_stats 0','-comp_based_stats 1','-comp_based_stats 2','-seg yes','-seg yes -soft_masking true','-lcase_masking','-max_target_seqs 3','-max_target_seqs 3 -outfmt 6','-num_descriptions 2 -num_alignments 1','-line_length 40','-max_hsps 1','-culling_limit 1','-qcov_hsp_perc 40','-dbsize 1000000','-searchsp 3000000 -outfmt 7','-export_search_strategy st','-strand minus','-query_gencode 4','-sum_stats false','-xdrop_gap_final 10','-use_sw_tback -outfmt 6','-h','-version','-bogus','-query_loc 9000-9100','-max_target_seqs 0','-matrix PAM30','-matrix BLOSUM45','-gapopen 7 -gapextend 2','-word_size 2','-word_size 4','-threshold 14','-seqidlist @pids.txt','-negative_seqidlist @pids.txt','-taxids 9606','-taxids 10090','-gap_trigger 18'):
                c.append((p,b+x))
            c.append((p,f'-query @q0.fa -db {d}{r}')); c.append((p,f'-query @qpe.fa -db {d}{r}')); c.append((p,f'-query @qpe.fa -db {d}{r} -outfmt 11')); c.append((p,f'-query @bad.fa -db {d}{r}')); c.append((p,f'-query {q} -db @nosuch{r}')); c.append((p,f'-db {d}{r}',{},q)); c.append((p,f'-query {q}{r}')); c.append((p,b,{'BLAST_MT_QUERY_BATCH_SIZE':'300'})); c.append((p,b+'-num_threads 2 -mt_mode 1',{'BLAST_MT_QUERY_BATCH_SIZE':'100'}));c.append((p,b+'-num_threads 2 -mt_mode 1',{'BLAST_MT_QUERY_BATCH_SIZE':'x'}))
            if w!='rps':
                for n in (2,3,0):
                    for f in (0,6,7,5,11,15,16,17,10,2): c.append((p,b+f'-num_iterations {n} -outfmt {f}'))
                    for x in ('-out_pssm o.asn','-out_ascii_pssm o.txt','-out_pssm o.asn -out_ascii_pssm o.txt -save_pssm_after_last_round','-out_pssm o.asn -out_ascii_pssm o.txt -save_each_pssm','-inclusion_ethresh 1e-20','-inclusion_ethresh 1','-pseudocount 5','-comp_based_stats 0','-comp_based_stats 2','-num_threads 3','-evalue 1e-80','-use_sw_tback','-export_search_strategy st','-max_target_seqs 2','-html','-seg yes'): c.append((p,one+f'-num_iterations {n} '+x))
                for x in ('-out_pssm o.asn','-out_ascii_pssm o.txt','-out_pssm o.asn -save_pssm_after_last_round','-out_ascii_pssm o.txt -save_pssm_after_last_round','-out_pssm o.asn -out_ascii_pssm o.txt -save_each_pssm','-num_iterations 2 -taxids 10090','-num_iterations x','-num_iterations -1'): c.append((p,b+x)); c.append((p,one+x))
                S1=f'-query {q} -subject @sp.fa{r} '; c.append((p,S1)); c.append((p,S1+'-outfmt 6')); c.append((p,S1+'-num_iterations 2')); c.append((p,S1+'-outfmt 11'))
            if p=='psiblast':
                for i in ('-in_pssm @p.asn','-in_msa @msa.fa','-in_msa @msa.fa -msa_master_idx 3','-in_msa @msa.fa -ignore_msa_master','-query @qp1.fa -phi_pattern @phi.txt'):
                    for x in ('','-outfmt 6','-outfmt 11','-outfmt 5','-outfmt 15','-num_iterations 2','-num_iterations 3 -outfmt 6','-num_iterations 2 -outfmt 11','-out_pssm o.asn -out_ascii_pssm o.txt','-num_iterations 2 -out_pssm o.asn -out_ascii_pssm o.txt -save_each_pssm','-save_pssm_after_last_round -out_pssm o.asn','-num_threads 2','-export_search_strategy st','-comp_based_stats 0','-html','-outfmt 7'): c.append((p,i+' -db @pdb '+x))
                c.append((p,'-in_pssm @p.asn -query @qp1.fa -db @pdb')); c.append((p,'-in_pssm @bad.fa -db @pdb')); c.append((p,'-in_msa @bad.fa -db @pdb')); c.append((p,'-in_msa @msa.fa -msa_master_idx 9 -db @pdb')); c.append((p,'-query @qp1.fa -phi_pattern @bad.fa -db @pdb')); c.append((p,'-query @qp.fa -phi_pattern @phi.txt -db @pdb')); c.append((p,'-in_pssm @p.asn -subject @sp.fa'))
            if p=='deltablast':
                for x in ('','-outfmt 6','-outfmt 7','-outfmt 5','-outfmt 11','-outfmt 15','-html','-num_iterations 2','-num_iterations 2 -outfmt 6','-num_iterations 2 -outfmt 11','-domain_inclusion_ethresh 1e-110','-domain_inclusion_ethresh 1','-num_threads 3','-max_target_seqs 2'): c.append((p,b+'-show_domain_hits '+x)); c.append((p,one+x))
                c.append((p,one.replace('@delta','@nosuch'))); c.append((p,one.replace('@delta','@pdb')))
    if w=='seed':
        for x in ('','-h','-help','-version','-db @pdb','-subject @sp.fa','-db @pdb -subject @sp.fa','-pattern @pat1.txt -db @pdb','-pattern @pat2.txt -db @pdb','-pattern @pat1.txt -subject @sp.fa','-pattern @pat2.txt -subject @sp.fa','-pattern @pat2.txt -db @praw','-pattern @pat2.txt -db @pdb -out o','-pattern @pat2.txt -db @nosuch','-pattern @nosuch -db @pdb','-pattern @bad.fa -db @pdb','-pattern @q0.fa -db @pdb','-pattern @pat2.txt','-pattern @pat1.txt -db @ndb','-pattern @pat1.txt -subject @bad.fa','-pattern @pat3.txt -db @pdb','-pattern @pat4.txt -db @pdb','-pattern @pat5.txt -db @pdb','-pattern @pat6.txt -db @pdb'): c.append(('seedtop',x)); c.append(('seedtop',x,{},'@pat2.txt'))
    if w=='err':
        for p in progs:
            q,d=P[p]; a='p' if p in('blastp','tblastn') else 'n'; o='n' if a=='p' else 'p'
            for f in (0,5,6,7,11,15,17):
                c.append((p,f'-query @q0.fa -db {d} -outfmt {f}')); c.append((p,f'-query @q{a}e.fa -db {d} -outfmt {f}'))
            for x in (f'-db {d}',f'-query {q}',f'-query {q} -db @nosuch',f'-query @nosuch.fa -db {d}',f'-query @bad.fa -db {d}',f'-query @q{o}1.fa -db {d}',f'-query {q} -db {d} -bogus',f'-query {q} -db {d} -evalue abc',f'-query {q} -db {d} -evalue -1',f'-query {q} -db {d} -evalue 0',f'-query {q} -db {d} -outfmt 20',f'-query {q} -db {d} -outfmt x',f'-query {q} -db {d} -subject {S[p]}',f'-query {q} -subject @q0.fa',f'-query {q} -subject @bad.fa',f'-query {q} -subject @nosuch.fa',f'-query {q} -db {d} -out /nosuch/x',f'-query {q} -db {d} -num_threads 0',f'-query {q} -db {d} -query_loc 5000-6000',f'-query {q} -db {d} -query_loc 10-5',f'-query {q} -db {d} -query_loc x',f'-query {q} -db {d} -task nosuch',f'-query {q} -db {d} -seqidlist @nosuch',f'-query {q} -db {d} -taxids abc',f'-query {q} -db {d} -gilist @nosuch',f'-query {q} -db {d} -import_search_strategy @bad.fa',f'-import_search_strategy @bad.fa',f'-query {q} -db {d} -seg bad',f'-query {q} -db {d} -dust bad',f'-query {q} -db {d} -max_target_seqs 0',f'-query {q} -db {d} -outfmt 6 -out res.txt',f'-query {q} -db {d} -max_target_seqs 2 -num_descriptions 5',f'-query {q} -db {d} -culling_limit 1 -best_hit_overhang 0.1',f'-query {q} -db {d} -word_size 1',f'-query {q} -db {d} -word_size 40','-version','-h','',f'-query {q} -db {S[p]}',f'-query {q} -db {d} -num_threads 500 -outfmt 6',f'-query {q} -db {d} -dbsize 0',f'-query {q} -db {d} -export_search_strategy /nosuch/x'):
                c.append((p,x))
            c.append((p,(f'-query {q} -db {d} {d}').replace(f'{d} {d}','X').replace(' ','~').replace('X',f'{d} {d}')));c.append((p,(f'-query {q} -db ').replace(' ','~')+f'{d} {R[p]}~-outfmt~0'));c.append((p,(f'-query {q} -db ').replace(' ','~')+f'{d} {R[p]}~-outfmt~15'))
            for inp in (q,'@q0.fa','@bad.fa'): c.append((p,f'-db {d} -outfmt 0',{},inp)); c.append((p,f'-query - -db {d} -outfmt 6',{},inp))
            for e in ({'BATCH_SIZE':'300'},{'BATCH_SIZE':'x'},{'BATCH_SIZE':''},{'BLASTDB':'@'},{'ADAPTIVE_CBS':'1'}): c.append((p,f'-query {q} -db {d} -outfmt 0',{k:v.replace('@',O_) for k,v in e.items()}))
    if w=='strat':
        import glob
        F=['','-outfmt 6','-outfmt 7 -evalue 1e-5','-out o.txt','-num_threads 3','-outfmt 5','-export_search_strategy st2','-max_target_seqs 3 -outfmt 6','-query @qp1.fa','-db @praw','-outfmt 11','-word_size 4']
        for f in sorted(os.path.basename(f) for f in glob.glob(O_+'more/*.st')):
            for x in F: c.append((f.split('_')[0],f'-import_search_strategy @more/{f} {x}'+(' -rpsdb @delta' if f[:2]=='de' else '')))
    if w=='xml': # files by oracle_cxx/examples/toxml.rs
        import glob
        X=O_+'xml/'; f=lambda p: sorted(os.path.basename(f) for f in glob.glob(X+p))
        for a in f('*.xml'):
            if '_' in a:
                for x in ('','-outfmt 6','-export_search_strategy st2 -outfmt 7'): c.append((a.split('_')[0],f'-import_search_strategy @xml/{a} {x}'+(' -rpsdb @delta' if a[:2]=='de' else '')))
            elif a[:4]=='pssm':
                for x in ('','-outfmt 11','-num_iterations 2 -out_pssm o.asn -out_ascii_pssm o.txt'): c.append(('psiblast',f'-in_pssm @xml/{a} -db @pdb {x}'))
                c.append(('tblastn',f'-in_pssm @xml/{a} -db @ndb'))
            else:
                for x in ('','-outfmt 6','-outfmt 11','-outfmt 5'): c.append(('blast_formatter',f'-archive @xml/{a} {x}'))
    if w=='tags': # alignments with [name=value] in the definition lines
        rows=[l for l in open(O_+'msa.fa').read().split('>') if l]
        T=['[organism=Homo sapiens] [strain=x] title','[org=Mus musculus][taxid=10090] [host=cat] [host=dog]','[moltype=mRNA] [tech=est] [completeness=complete]','[protein=abc] [prot-desc=d e] [ec-number=1.2.3.4] [activity=x]','[secondary-accession=AB000001-AB000012, U12345] [keyword=a;b]','[secondary=A*2]','[secondary=AB000001-AB0000*2]','[pmid=12] [pmid=13] [comment=c] [comment=d]','[pmid=x]','[location=mitochondrion] [origin=natural] [focus=true]','[location=nowhere]','[gene=x] [bogus=1] rest','[strand=double][strand=single]','[strain=a] [strain=A]','[fwd-primer-seq=(ACGT,GGTT:AA)] [fwd-primer-name=a,b] [rev-primer-seq=CC]','[bioproject=PRJNA1] [sra=SRR1,SRR2] [project=1,2]','[dbxref=a:b] [lineage=l; m] [division=PRI] [gcode=1] [mgcode=x]','[topology=circular] [molecule=aa]','[germline=true] [plasmid-name=p] [note=n]','[germline=no]']
        for i,t in enumerate(T):
            for k in (0,1):
                r=list(rows); h,s=r[k].split('\n',1); r[k]=h.split()[0]+' '+t+'\n'+s
                open(O_+f'tag{i}_{k}.fa','w').write('>'+'>'.join(r))
                for x in ('','-outfmt 6','-outfmt 11','-outfmt 5','-out_pssm o.asn -out_ascii_pssm o.txt'): c.append(('psiblast',f'-in_msa @tag{i}_{k}.fa -db @pdb {x}'))
    if w=='vols':
        Q={'blastp':('@qp.fa','p'),'blastn':('@qn.fa','n'),'blastx':('@qn.fa','p'),'tblastn':('@qp.fa','n'),'tblastx':('@qn.fa','n'),'psiblast':('@qp1.fa','p')}
        for p,(q,k) in Q.items():
            for v in ('v%s'%k,'v%si'%k):
                for x in ('','-outfmt 6','-num_threads 4 -outfmt 6','-num_threads 4 -mt_mode 1 -outfmt 6','-num_threads 3 -mt_mode 1','-num_threads 3 -mt_mode 2 -outfmt 7','-mt_mode 1 -num_threads 2 -outfmt 5','-num_threads 5 -mt_mode 1 -outfmt 11','-max_target_seqs 5 -num_threads 4 -outfmt 6','-num_threads 4 -num_descriptions 5 -num_alignments 3','-num_threads 2 -mt_mode 1 -html','-num_threads 4 -mt_mode 1 -outfmt 15','-num_threads 4 -evalue 1e-20 -max_hsps 1 -outfmt 10','-num_threads 3 -mt_mode 1 -outfmt 17' if p=='blastn' else '-num_threads 3 -mt_mode 1 -outfmt 16'):
                    c.append((p,f'-query {q} -db @more/{v} {x}'))
    if w=='misc_':
        for p,q,d in (('blastp','tpq','tp'),('blastn','tnq','tn'),('blastx','tnq','tp'),('tblastn','tpq','tn')):
            for i in ('','i'):
                for x in ('-outfmt %d'%n for n in (0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,18)):
                    c.append((p,f'-query @more/{q}.fa -db @more/{d}{i} {x}'+(' -out o' if x[-2:] in('13','14') else '')))
                for x in ('-html','-html -outfmt 2','-parse_deflines','-parse_deflines -outfmt 5','-num_descriptions 2 -num_alignments 9'): c.append((p,f'-query @more/{q}.fa -db @more/{d}{i} {x}'))
                for x in ('stitle salltitles','qseqid stitle','sallseqid salltitles sallacc'): c.append((p,f'-query~@more/{q}.fa~-db~@more/{d}{i}~-outfmt~6 {x}'))
        for p,q,d in (('blastp','lp','@pdb'),('tblastn','lp','@ndb'),('blastn','ln','@ndb'),('blastx','ln','@pdb'),('blastx','mn','@pdb'),('tblastx','mn','@ndb'),('blastn','mn','@ndb -task blastn'),('rpstblastn','mn','@rps'),('rpsblast','lp','@rps'),('psiblast','lp','@pdb'),('blastp','lp','@pdb -use_sw_tback')):
            for x in ('-outfmt 6','','-num_threads 4 -outfmt 6','-num_threads 4 -mt_mode 1 -outfmt 7','-outfmt 5 -evalue 1e-10','-outfmt 6 -lcase_masking -max_target_seqs 6'): c.append((p,f'-query @more/{q}.fa -db {d} {x}'))
        for p,q,d in (('blastp','idsp','pdb'),('blastn','idsn','ndb'),('blastx','idsn','pdb'),('tblastn','idsp','ndb'),('psiblast','idsp','pdb'),('blastn','idsn','more/tni'),('blastp','idsp','more/tpi')):
            for x in ('','-outfmt 6','-parse_deflines -outfmt 6','-query_loc 5-50 -outfmt 7'): c.append((p,f'-query @more/{q} -db @{d} {x}'))
    if w in('arch','archx'):
        import glob
        A=sorted(os.path.basename(f) for f in glob.glob(sys.argv[1]+'/prog/arch/*.asn'))
        F=['','-outfmt 6','-outfmt 7','-outfmt 11','-outfmt 5','-outfmt 15','-outfmt 16 -parse_deflines','-outfmt 3 -html'] if w=='arch' else ['-outfmt 1','-outfmt 2','-outfmt 4 -show_gis','-outfmt 8','-outfmt 9','-outfmt 10','-outfmt 12','-outfmt 13 -out o.json','-outfmt 14 -out o.xml','-outfmt 17','-outfmt 6~delim=;~qaccver~saccver~pident~stitle~staxids~sseq','-html -num_descriptions 3 -num_alignments 2','-max_target_seqs 2 -outfmt 7','-sorthits 3 -sorthsps 2','-line_length 90','-parse_deflines -out o.txt']
        for a in A:
            for f in F:
                if '~' in f:
                    n,_,r=f.partition(' '); c.append(('blast_formatter',f'-archive~@arch/{a}~{n}~'+r.replace('~',' ')))
                else: c.append(('blast_formatter',f'-archive @arch/{a} {f}'))
        if w=='arch':
            for x in ('','-help','-h','-version','-rid','-archive @nofile','-archive @arch/p.asn -rid X','-archive @arch/p.asn -outfmt 13','-archive @arch/p.asn -outfmt 99','-foo','-archive @arch/p.asn -num_alignments x'): c.append(('blast_formatter',x))
            c.append(('blast_formatter','-archive -',{},'@arch/p.asn'))
    if w=='magic': # with N= the programs of Magic-BLAST 1.7.2
        a=lambda x,*y: c.append(('magicblast',x,*y))
        for db in ('-db @mb/gdb','-db @mb/ldb','-db @mb/tdb -reftype transcriptome','-subject @mb/genome.fa','-subject @mb/genloc.fa.gz','-subject @mb/genloc.fa -parse_deflines F'):
            for q in ('-query @mb/r1.fa','-query @mb/r1.fa -query_mate @mb/r2.fa','-query @mb/inter.fa -paired','-query @mb/r1.fastc -infmt fastc','-query @mb/r1.fq -infmt fastq','-query @mb/r1.fq.gz -query_mate @mb/r2.fq.gz -infmt fastq','-query @mb/r1.asn -query_mate @mb/r2.asn -infmt asn1','-query @mb/odd.fa','-query @mb/long.fa'):
                for f in ('','-outfmt tabular','-outfmt asn'): a(f'{q} {db} {f}')
        for q in ('-query @mb/r1.asn','-query @mb/inter.asn -paired','-query @mb/r1.asnb -query_mate @mb/r2.asnb','-query @mb/inter.asnb -paired','-query @mb/r1.asnb'):
            for f in ('','-outfmt tabular','-outfmt asn'): a(f'{q} -infmt asn1{"b" if "asnb" in q else ""} -db @mb/gdb {f}')
        P2='-query @mb/r1.fq -query_mate @mb/r2.fq -infmt fastq -db @mb/gdb '; S1='-query @mb/r1.fa -db @mb/gdb '
        opts=['-word_size 12','-word_size 16','-word_size 24','-word_size 11','-gapopen 5 -gapextend 2','-gapextend 8','-penalty -8','-penalty -1','-penalty 1','-perc_identity 95','-perc_identity 101','-score 50','-score L,0,0.6','-score L,-5.5,1','-score L,1','-score L,a,b','-score x','-score 0','-max_edit_dist 2','-max_edit_dist 0','-splice F','-splice F -outfmt tabular','-splice x','-reftype transcriptome','-reftype x','-limit_lookup F','-max_db_word_count 2','-max_db_word_count 100','-max_db_word_count 1','-max_db_word_count 255','-lookup_stride 3','-lookup_stride 7 -limit_lookup F',
          '-lcase_masking','-validate_seqs F','-validate_seqs F -outfmt tabular','-max_intron_length 100','-max_intron_length 0','-max_intron_length -1','-max_intron_length 2000 -outfmt tabular','-no_unaligned','-no_unaligned -outfmt tabular','-no_unaligned -outfmt asn','-no_discordant','-no_discordant -outfmt tabular','-no_discordant -outfmt asn','-no_discordant -no_unaligned','-md_tag','-no_query_id_trim','-tag abc','-tag abc -outfmt tabular','-tag a\\tb\\tc','-tag a\\tb -outfmt tabular','-fr','-rf','-fr -rf','-fr -outfmt tabular','-rf -outfmt asn','-fr -no_discordant','-rf -no_discordant -no_unaligned',
          '-out o','-out o.gz -gzo','-gzo','-gzo -out o -out_unaligned u','-out_unaligned u','-out o -out_unaligned u','-out_unaligned u -unaligned_fmt fasta','-out_unaligned u -unaligned_fmt tabular','-out_unaligned u -unaligned_fmt sam -outfmt tabular','-out_unaligned u -outfmt asn','-out_unaligned u -outfmt tabular -unaligned_fmt fasta -no_discordant','-out_unaligned u -no_unaligned','-unaligned_fmt fasta','-unaligned_fmt x','-outfmt 6','-parse_deflines F','-parse_deflines F -outfmt tabular','-seqidlist @mb/gis.txt','-negative_seqidlist @mb/gis.txt','-taxids 9606','-gilist @mb/gis.txt','-num_threads 0','-num_threads 1','-dust yes','-evalue 1','-max_target_seqs 3','-remote','-version','-paired','-mt_mode 1']
        for o in opts: a(P2+o); a(S1+o)
        for o in ('','-h','-help','-version','-version-full','-foo','-db @mb/gdb','-query @mb/r1.fa','-query @mb/r1.fa -db @mb/nodb','-query @mb/nofile -db @mb/gdb','-query @mb/empty.fa -db @mb/gdb','-query @mb/r1.fa -subject @mb/empty.fa','-query @mb/r1.fa -subject @mb/nofile','-query @mb/r1.fa -db @mb/gdb -subject @mb/genome.fa','-query_mate @mb/r2.fa -db @mb/gdb','-query @mb/r1.fa -db @mb/gdb -infmt x','-query @mb/r1.fa -db @mb/gdb -infmt fastq','-query @mb/r1.fq -db @mb/gdb','-query @mb/r1.fa -db @mb/gdb -infmt asn1','-query @mb/r1.fa -db @mb/gdb -infmt asn1b','-query @mb/r1.asn -db @mb/gdb -infmt asn1b','-query @mb/r1.fa -db @mb/gdb -infmt fastc','-query @mb/trunc.fq -db @mb/gdb -infmt fastq','-sra x -query @mb/r1.fa -db @mb/gdb','-sra x -infmt fasta -db @mb/gdb','-sra_cache -query @mb/r1.fa -db @mb/gdb','-sra_batch @mb/empty.fa -db @mb/gdb','-sra x -sra_batch @mb/empty.fa -db @mb/gdb','-query @mb/r1.fa -query_mate @mb/empty.fa -db @mb/gdb','-query @mb/r1.fa -query_mate @mb/odd.fa -db @mb/gdb','-query @mb/odd.fa -query_mate @mb/r1.fa -db @mb/gdb','-query @mb/odd.fa -paired -db @mb/gdb'): a(o)
        for f in ('trunc','nolen','garb','set'):
            for p in ('','-paired','-query_mate @mb/r2.asn','-outfmt tabular'): a(f'-query @mb/{f}.asn -infmt asn1 -db @mb/gdb {p}')
        a('-db @mb/gdb',{},'@mb/r1.fa'); a('-db @mb/gdb -infmt fastq -outfmt tabular',{},'@mb/r1.fq')
        for e in ({'BATCH_NUM_SEQS':'50'},{'BATCH_NUM_SEQS':'7'},{'BATCH_NUM_SEQS':'x'},{'BATCH_SIZE':'3000'},{'SEQ_ID_PREFER_ACCESSION_OVER_GI':'0'}):
            for f in ('','-outfmt tabular','-outfmt asn'): a(P2+f,e); a('-query @mb/odd.fa -db @mb/gdb '+f,e)
    return c
