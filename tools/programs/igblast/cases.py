# usage: cases.py: writes the command lines igA.txt (igblastn), igP.txt (igblastp) and igE.txt (errors, large input) to the current directory
import random
r=random.Random(3); out=[]
org=[('$HV','human','h.fa','$C'),('$MV','mouse','m.fa',''),('$RV','rhesus_monkey','r.fa','')]
opts=['-domain_system kabat','-show_translation','-extend_align5end','-extend_align3end','-extend_align5end -extend_align3end','-min_D_match 7','-min_D_match 12','-V_penalty -2','-V_penalty -3','-D_penalty -4','-D_penalty -4 -J_penalty -3 -allow_vdj_overlap','-J_penalty -1','-num_clonotype 3','-num_clonotype 0','-min_V_length 60','-min_V_length 200','-min_J_length 20','-min_J_length 40','-num_alignments_V 1','-num_alignments_V 10','-num_alignments_V 0','-num_alignments_D 1','-num_alignments_J 5 -num_alignments_D 0','-num_alignments_V 1 -num_alignments_D 1 -num_alignments_J 1','-evalue 1','-evalue 1e-20','-word_size 7','-word_size 15','-gapopen 2 -gapextend 2','-gapopen 5 -gapextend 2','-strand plus','-strand minus','-parse_deflines','-lcase_masking','-query_loc 20-250','-ungapped','-dbsize 1000000','-searchsp 100000000','-sum_stats true','-num_descriptions 2','-num_alignments 3','-line_length 100','-num_threads 4','-num_threads 3','-show_gis','-clonotype_out /dev/stdout','-ig_seqtype TCR','-d_frame_data $X/mouse_D.frame','-db $D/mouse_gl_VDJ/mouse_gl_V','-db $D/airr_c_human/airr_c_human_ig.V -focus_on_V_segment','-db $D/mouse_gl_VDJ/mouse_gl_V -num_alignments 20 -num_descriptions 20']
fm=['3','4','7','19','19','3',"'7 std qseq sseq btop'","'7 qseqid sseqid pident qframe sframe score'"]
for i in range(270):
    o=r.choices(org,[5,4,2])[0]; f=fm[i%len(fm)]
    n=r.choice([0,1,1,1,2,2,3]); x=[] if i>=len(opts) else [opts[i]]
    x+=r.sample(opts,n); seen=set(); y=[]
    for k in x:
        names={t for t in k.split() if t[0]=='-' and not t[1:2].isdigit()}
        if names&seen: continue
        seen|=names; y.append(k)
    if '-V_penalty -1' in y: pass
    aux='' if r.random()<.15 else f'-auxiliary_data $X/{o[1]}_gl.aux'
    c=o[3] if r.random()<.5 else ''
    if o[1]=='human' and r.random()<.15: y.append('-germline_db_V_seqidlist human_V.ids'+(' -germline_db_J_seqidlist human_J.ids' if r.random()<.5 else ''))
    if c and r.random()<.3: y.append('-num_alignments_C 1')
    out.append(f'igblastn {o[0]} {aux} {c} -query {r.choice([o[2]]*6+["clone.fa","odd.fa"])} -outfmt {f} '+' '.join(y))
open('igA.txt','w').write('\n'.join(out)+'\n')
P=[]
po=['-domain_system kabat','-num_alignments_V 1','-num_alignments_V 8','-evalue 1e-10','-word_size 2','-matrix BLOSUM45','-matrix PAM70','-gapopen 9 -gapextend 1','-seg yes','-comp_based_stats 2','-num_threads 4','-parse_deflines','-query_loc 5-80','-min_V_length 30','-extend_align5end','-threshold 13','-window_size 0','-num_descriptions 1','-line_length 80','-ungapped','-db $D/mouse_gl_VDJ/mouse_gl_V','-db $D/airr_c_human/airr_c_human_ig.V -focus_on_V_segment','-lcase_masking','-show_gis','-num_alignments 2']
for i in range(90):
    h=r.random()<.5; x=[po[i]] if i<len(po) else r.sample(po,2)
    P.append(f"igblastp -germline_db_V {'$D/airr_c_human/airr_c_human_ig.V -organism human' if h else '$D/mouse_gl_VDJ/mouse_gl_V -organism mouse'} -query {'hp.fa' if h else 'mp.fa'} -outfmt {r.choice(['3','4','7','7','19'])} "+' '.join(x))
open('igP.txt','w').write('\n'.join(P)+'\n')
E='''igblastn
igblastn -query h.fa
igblastn $HV
igblastn $HV -query none.fa
igblastn $HV -query empty.fa
igblastn $HV -query empty.fa -outfmt 19
igblastn $HV -query odd.fa
igblastn $HV -query odd.fa -outfmt 7
igblastn $HV -query odd.fa -outfmt 19 -auxiliary_data $X/human_gl.aux
igblastn $HV -query odd.fa -parse_deflines -outfmt 19
igblastn $HV -query h.fa -outfmt 0
igblastn $HV -query h.fa -outfmt 6
igblastn $HV -query h.fa -outfmt 11
igblastn $HV -query h.fa -outfmt '19 std'
igblastn $HV -query h.fa -outfmt '7 nosuchfield'
igblastn $HV -query h.fa -auxiliary_data none.aux
igblastn $HV -query h.fa -auxiliary_data h.fa
igblastn $HV -query h.fa -custom_internal_data none.ndm
igblastn $HV -query h.fa -custom_internal_data $I/human/human.ndm.kabat -outfmt 19
igblastn $HV -query h.fa -custom_internal_data $I/mouse/mouse.ndm.imgt -outfmt 3
igblastn $HV -query h.fa -d_frame_data none.frame
igblastn $HV -query h.fa -V_penalty -4
igblastn $HV -query h.fa -V_penalty 1
igblastn $HV -query h.fa -min_D_match 4
igblastn $HV -query h.fa -min_V_length 3
igblastn $HV -query h.fa -domain_system foo
igblastn $HV -query h.fa -ig_seqtype foo
igblastn $HV -query h.fa -allow_vdj_overlap
igblastn $HV -query h.fa -db nosuchdb
igblastn $HV -query h.fa -germline_db_V_seqidlist none.ids
igblastn $HV -query h.fa -c_region_db nosuch
igblastn $HV -query h.fa -num_threads 0
igblastn $HV -query h.fa -word_size 3
igblastn $HV -query h.fa -gapopen 1 -gapextend 1
igblastn $HV -query h.fa -focus_on_V_segment
igblastn $HV -query h.fa -clonotype_out nodir/x
igblastn -germline_db_V nosuch -query h.fa
igblastn -germline_db_V $D/airr_c_human/airr_c_human_ig.V -query h.fa -organism human
igblastn -germline_db_V $D/airr_c_human/airr_c_human_ig.V -germline_db_J $D/airr_c_human/airr_c_human_ig.J -query h.fa -organism human
igblastn -germline_db_V $I/human/human_V -germline_db_J $D/mouse_gl_VDJ/mouse_gl_J -germline_db_D $D/mouse_gl_VDJ/mouse_gl_D -query h.fa -organism human -outfmt 19
igblastn -germline_db_V $I/human/human_TR_V -germline_db_J $D/mouse_gl_VDJ/mouse_gl_J -germline_db_D $D/mouse_gl_VDJ/mouse_gl_D -query h.fa -organism human -ig_seqtype TCR -outfmt 19
igblastn $MV -organism human -query h.fa
igblastn -germline_db_V $D/mouse_gl_VDJ/mouse_gl_V -germline_db_J $D/mouse_gl_VDJ/mouse_gl_J -germline_db_D $D/mouse_gl_VDJ/mouse_gl_D -organism rat -query m.fa -outfmt 7
igblastn -germline_db_V $D/mouse_gl_VDJ/mouse_gl_V -germline_db_J $D/mouse_gl_VDJ/mouse_gl_J -germline_db_D $D/mouse_gl_VDJ/mouse_gl_D -organism rabbit -query m.fa -outfmt 19
igblastn -germline_db_V $D/mouse_gl_VDJ/mouse_gl_V -germline_db_J $D/mouse_gl_VDJ/mouse_gl_J -germline_db_D $D/mouse_gl_VDJ/mouse_gl_D -organism dog -query m.fa -outfmt 19
igblastn $HV -query h2k.fa -outfmt 19 -auxiliary_data $X/human_gl.aux -num_threads 4 $C
igblastn $HV -query h2k.fa -outfmt 7 -num_threads 3
igblastn $HV -query h2k.fa -outfmt 3 -num_threads 4 -auxiliary_data $X/human_gl.aux
igblastn $HV -query h2k.fa -outfmt 19 -auxiliary_data $X/human_gl.aux -clonotype_out /dev/stdout
igblastp
igblastp -query hp.fa
igblastp -germline_db_V nosuch -query hp.fa
igblastp -germline_db_V $D/airr_c_human/airr_c_human_ig.V -query empty.fa
igblastp -germline_db_V $D/airr_c_human/airr_c_human_ig.V -query odd.fa
igblastp -germline_db_V $D/airr_c_human/airr_c_human_ig.V -query h.fa -organism human
igblastp -germline_db_V $D/airr_c_human/airr_c_human_ig.V -query hp.fa -outfmt 0
igblastp -germline_db_V $D/airr_c_human/airr_c_human_ig.V -query hp.fa -organism dog'''
open('igE.txt','w').write(E+'\n')
