import random,sys
def get(s,j): return globals()[s](j['dbs'],j['tax'])
F=['%f','%s','%a','%i','%g','%o','%t','%l','%h','%T','%X','%e','%L','%C','%S','%N','%B','%K','%P','%n','%d','%b','%m1','%m40','%m','%z','x%%y %a','%a|%l|%t\\n','%','%a%','%f %d','plain','']
def cmd(dbs,tax):
    r=random.Random(1); c=[]
    for k,rows in dbs.items():
        n,t=k.split('|'); b='blastdbcmd -db %s -dbtype %s '%(n,t); g='blastdbcmd -db %s '%n
        ids=[x for y in rows for x in(y[1],y[5].split(' ')[0]) if x!='N/A']; gis=[y[2] for y in rows if y[2].isdigit()]; pigs=[y[3] for y in rows if y[3].isdigit()]; tx=[y[4] for y in rows]
        q=lambda x:"'"+x.replace("'","")+"'"
        c+=[b+'-info',b+'-info -exact_length',b+'-metadata',b+'-metadata -metadata_output_prefix s3://a/b',g+'-info']
        c+=[b+'-tax_info '+x for x in('','-outfmt "%T %n"','-outfmt "%S|%L|%K%%%B x%q"','-outfmt "%n"','-outfmt "a%fb%Tc"')]
        c+=[b+'-entry all -outfmt '+q(f) for f in F]
        c+=[b+'-entry all '+x for x in('','-long_seqids','-ctrl_a','-ctrl_a -long_seqids','-line_length 13','-line_length 100000','-strand minus','-strand minus -long_seqids','-range 5-20','-range 5-','-range 5- -strand minus','-range 7-31 -long_seqids','-range 7-31 -long_seqids -strand minus','-range 100000-200000','-range 3-3 -outfmt "%a %s"','-range 10- -outfmt %s -strand minus','-mask_sequence_with 40','-mask_sequence_with 1','-mask_sequence_with 40 -range 3-90','-mask_sequence_with 40 -strand minus','-mask_sequence_with 40 -strand minus -range 3-90 -long_seqids','-mask_sequence_with 40 -range 3-90 -strand minus','-mask_sequence_with 40 -outfmt "%s"','-mask_sequence_with 40 -outfmt "%s" -range 9-77 -strand minus','-mask_sequence_with 40 -outfmt "%m40"','-target_only','-get_dups')]
        some=r.sample(ids,min(5,len(ids)))+r.sample(gis,min(3,len(gis)))
        for x in some:
            c+=[b+'-entry %s %s'%(q(x),o) for o in('','-target_only','-get_dups','-outfmt "%a %i %g %t %T %o"','-target_only -outfmt "%a %i %g %t %T"','-outfmt %b -target_only','-outfmt %d','-long_seqids -target_only -range 2-9')]
            v=x.split('.')[0]; c+=[b+'-entry '+q(z) for z in(v,v.lower(),'lcl|'+x,'gi|'+x,'ref|'+x+'|',x+'|',x[:-1])]
        if some: c+=[b+'-entry '+q(','.join(some)),b+'-entry '+q(','.join(some+['nosuch','NP_1'])),b+'-outfmt "%a %l" -target_only -entry '+q(','.join(some))]
        c+=[b+'-entry nosuch',b+'-entry 1',b+'-entry ""',b+'-entry ,']
        c+=[b+'-ipg %s'%x for x in r.sample(pigs,min(3,len(pigs)))+['0','99999999']]
        L=some*2+['nosuch']; r.shuffle(L); m='minus' if t=='nucl' else ''
        sp=['','5-10','3-','%s'%m,'2-9 %s'%m,'40','1','%s 40 4-44'%m,'x','9-2','0-4','-','99999-','5-99999']
        B=('\n'.join(x+r.choice([' ','\t','  '])+r.choice(sp) for x in L)+'\n').encode(); B2=('\n'.join(x for x in L)).encode(); B3=('\n\n'+'\r\n'.join('  '+x for x in L)+'\n \n').encode()
        for f in(B,B2,B3): c+=[(b+'-entry_batch in '+o,{'in':f},False) for o in('','-target_only','-get_dups','-outfmt "%a %s"','-outfmt "%a %l %t" -target_only','-long_seqids')]
        P=r.sample(pigs,min(6,len(pigs)))+['x','-1','123456789']
        if pigs: c+=[(b+'-ipg_batch in '+o,{'in':('\n'.join(x+' '+r.choice(sp) for x in P)).encode()},False) for o in('','-outfmt "%P %a %s"')]
        T=sorted(set(tx),key=lambda x:(len(x),x)); T=r.sample(T,min(3,len(T)))+['1','2','9605']
        for x in T: c+=[b+'-taxids %s %s'%(x,o) for o in('','-target_only','-no_taxid_expansion','-outfmt "%a %T %S"','-no_taxid_expansion -target_only -outfmt "%a %T"')]
        c+=[b+'-taxids '+q(', '.join(T)),b+'-taxids 1,x',(b+'-taxidlist in',{'in':('\n'.join(T)+'\n').encode()},False),(b+'-taxidlist in -outfmt %a',{'in':b'\n'},False)]
        c+=['BLASTDB=nowhere '+b+'-tax_info','BLASTDB=nowhere '+b+'-taxids 1 -outfmt "%a %S"']
    return c
def list_(dbs,tax):
    c=[]
    for d in('.','sub','nosuch','taxdb.bti',''):
        for o in('','-recursive','-remove_redundant_dbs','-recursive -remove_redundant_dbs','-dbtype prot','-dbtype nucl -recursive','-dbtype guess'):
            for f in('','-list_outfmt "%f %p"','-list_outfmt "%f|%p|%t|%d|%l|%n|%U|%v"','-list_outfmt "%%%f"','-list_outfmt "%x"','-list_outfmt ""','-list_outfmt "%"','-list_outfmt "a%fb%"'): c.append('blastdbcmd -list "%s" %s %s'%(d,o,f))
    return c
def lists(dbs,tax):
    # directories in which all databases can be opened
    c=[]; fs={'keep':b''}
    for o in('','-recursive','-remove_redundant_dbs','-dbtype prot','-dbtype nucl'):
        for f in('','-list_outfmt "%f|%p|%t|%d|%l|%n|%U|%v"','-list_outfmt "%n%%%n"'): c.append('blastdbcmd -list sub %s %s'%(o,f))
    return c
def misc(dbs,tax):
    b='blastdbcmd '
    return [b+x for x in('-help','-h','-version','-show_blastdb_search_path','','-db srcp','-db nosuch -info','-db srcp -dbtype nucl -info','-db srcp -info -entry all','-db srcp -metadata -info','-metadata_output_prefix x','-exact_length','-db srcp -entry all -range x','-db srcp -entry all -range 9-3','-db srcp -entry all -range -','-db srcp -entry all -range ""','-db srcp -entry all -range -5','-db srcp -entry all -range 0-5','-db srcp -entry all -line_length 0','-db srcp -entry all -strand both','-db srcp -entry all -mask_sequence_with nosuch','-db srcm -entry all -mask_sequence_with seg','-db srcm2 -entry all -mask_sequence_with -3','-db srcp -entry all -entry_batch x','-db srcp -entry_batch nosuch','-db srcp -entry_batch empty.pin -outfmt %a','-db "srcp rawp" -info','-db "srcp rawp" -entry all -outfmt "%o %a"','-db "srcp srcn" -info','-db \'"srcp" "rawp"\' -info','-db srcp -entry all -out /nosuch/x','-db srcp -ipg -1','-db srcp -ipg 1 -target_only','-db srcp -get_dups -target_only -entry all','-list . -db x','-list . -info','-list','-recursive','-show_blastdb_search_path -list .','-db srcp -tax_info -outfmt "none"','-db srcp -tax_info -outfmt "%"','-db ./srcp -info','-db sub/prot -info','-db ../db/srcp -info','-db srcp.pin -info','-db srcp -taxids 1 -entry x','-db srcp -taxids 1 -taxidlist x','-db srcp -long_seqids -info','-db srcp -entry all -long_seqids -target_only -outfmt %b','-info')]+['BLASTDB=%s blastdbcmd -show_blastdb_search_path'%x for x in('sub','sub:.','/nosuch','""')]+['BLASTDB=sub blastdbcmd -db prot -info','BLASTDB=sub:. blastdbcmd -db srcp -info',(b+'-db srcp -entry all -out o -outfmt "%a %t"',{},True),(b+'-db srcp -info -out o',{},True),(b+'-db srcp -metadata -out o',{},True),(b+'-db srcp -tax_info -out o',{},True),(b+'-db srcp -entry all',{'.ncbirc':b'[BLAST]\nLONG_SEQID=1\n'},False),(b+'-db srcp -entry all -out o',{'o':b'xxxx'},True),(b+'-db srcp -entry_batch -',{'stdin':b'AAA\n'},False)]
def alias(dbs,tax):
    r=random.Random(5); c=[]; b='blastdb_aliastool '
    for k,rows in dbs.items():
        n,t=k.split('|')
        ids=[x for y in rows for x in(y[1],y[5].split(' ')[0]) if x!='N/A']; gis=[y[2] for y in rows if y[2].isdigit()]; tx=sorted({y[4] for y in rows})
        a=b+'-db %s -dbtype %s -out o '%(n,t); I='\n'.join(r.sample(ids,min(4,len(ids)))+['nosuch']); G='\n'.join(r.sample(gis,min(4,len(gis)))+['7'])+'\n'; T='\n'.join(r.sample(tx,min(3,len(tx))))
        f={'g':G.encode(),'i':I.encode(),'t':T.encode()}
        c+=[(a+x,f,True) for x in('-gilist g','-gilist g -title "a b"','-seqidlist i','-taxidlist t','-oid_masks 1','-oid_masks 0','-oid_masks 3 -title x','')]
        c+=[(b+'-seqid_file_in i -seqid_db %s -seqid_dbtype %s'%(n,t),f,True),(b+'-seqid_file_in i -seqid_db %s -seqid_title "a t"'%n,f,True)]
        c+=[(b+'-dblist "%s %s" -dbtype %s -out o -title x'%(n,n,t),f,True),(b+'-dblist %s -dbtype %s -out o -title x -gilist g'%(n,t),f,True),(b+'-dblist "%s" -dbtype %s -out o -title x'%(n,'nucl' if t=='prot' else 'prot'),f,True)]
    G=[b'',b'1\n2\n3',b'# c\n\n5\r\n 6\n7 \nx\n-3\n+4\n99999999999\n',b'99999999999999999999999\n1',b'4\t5\n',b'#\n','\n'.join(str(r.randrange(1<<33)) for _ in range(500)).encode(),b'\0\0\0\0',b'\xff\xff\xff\xff\0\0\0\1\0\0\0\5',b'5\n5\n5\n',b'1\r2\r3\r']
    for g in G:
        c+=[(b+x,{'g':g},True) for x in('-gi_file_in g','-gi_file_in g -gi_file_out z','-gi_file_in - -gi_file_out z','-db srcp -gilist g -out o','-db srcn -dbtype nucl -gilist g -out sub/o','-dblist srcp -gilist g -out o -title t')]
    S=[b'',b'a\nb\nA\nb\n',b'#x\n\nNP_000002.1\r\ngi|5\n pdb|1ABC|A \n',b'x'*300+b'\n'+b'y'*70000+b'\nz',b'gb|AAA12345.1|\nsp|P01234|\nP01234\nlcl|q\ngnl|a|b\n1ABC_A\n1abc-Aa\n12\n']
    for s in S:
        c+=[(b+x,{'s':s},True) for x in('-seqid_file_in s','-seqid_file_in s -seqid_file_out z','-seqid_file_in s -seqid_title "t t"','-seqid_file_in s -seqid_db srcp','-seqid_file_in ./s -seqid_db srcp -seqid_dbtype nucl','-seqid_file_in s -seqid_db test_v4')]
    c+=[(b+x,{'l':b' srcp \n\nrawp','v':b'SRR1\n SRR2\n\n','e':b''},True) for x in('-help','-h','-version','','-out o','-db x','-db srcp -out o','-gi_file_in nosuch','-db srcp -gilist nosuch -out o','-db srcp -seqidlist nosuch -out o','-db srcp -taxidlist nosuch -out o','-dblist_file l -out o -title x -dbtype prot','-dblist_file l -out o -title x','-dblist_file e -out o -title x -dbtype prot','-dblist "srcp nosuch" -out o -title x -dbtype prot','-dblist_file v -out o -title x -dbtype prot','-vdblist "a b" -out o -title x -dbtype nucl','-vdblist_file v -out o -title x -dbtype nucl','-vdblist_file e -out o -title x -dbtype nucl','-vdblist "a b" -dblist srcn -out o -title x -dbtype nucl','-vdblist_file v -dblist_file l -out o -title x -dbtype prot','-vdblist a -vdblist_file v -out o -title x -dbtype prot','-dblist srcp -out o -title x','-dblist srcp -out o -dbtype prot','-dblist srcp -title o -dbtype prot','-dblist srcp -db x -out o -title x -dbtype prot','-num_volumes 0 -out o -title x -dbtype prot','-num_volumes 2 -out vols -title x -dbtype nucl','-num_volumes 3 -out vols -title x -dbtype nucl','-num_volumes 1 -out vols -title x -dbtype nucl','-num_volumes 2 -out nosuch -title x -dbtype nucl','-num_volumes 200 -out vols -title x -dbtype nucl','-num_volumes 2 -out vols -title x -dbtype prot','-num_volumes 2 -gilist l -out vols -title x -dbtype nucl','-seqid_file_info nosuch','-seqid_file_info v','-seqid_file_info e','-seqid_file_info srcp.pin','-db srcp -gilist g -seqidlist g -out o','-db srcp -oid_masks x -out o','-db srcp -oid_masks 1 -gilist l -out o','-gi_file_in l -out o','-seqid_file_in l -out o','-seqid_file_in l -gi_file_in l','-seqid_title x','-seqid_dbtype prot','-gi_file_in v -gi_file_out /nosuch/x','-seqid_file_in v -seqid_file_out /nosuch/x','-db srcp -taxidlist v -out /nosuch/o','-db srcp -taxidlist v -out sub/o','-db sub/prot -taxidlist v -out o','-db "srcp rawp" -taxidlist v -out o -title "multi"','-db "srcp rawp" -taxidlist v -out o')]
    return c
def check(dbs,tax):
    b='blastdbcheck '; c=[]
    for k,rows in dbs.items():
        n,t=k.split('|')
        for o in('','-verbosity 0','-verbosity 1','-verbosity 3','-full -verbosity 4','-full -no_isam -verbosity 3','-full -must_have_taxids -verbosity 3','-stride 2 -verbosity 4','-ends 2 -verbosity 4','-legacy -verbosity 3','-random 3','-cdd_delta -full -verbosity 3','-stride 3 -ends 1 -verbosity 4'):
            c+=[b+'-db %s -dbtype %s %s'%(n,t,o)]
        c+=[b+'-db %s %s'%(n,o) for o in('','-full -verbosity 3','-dbtype %s'%('nucl' if t=='prot' else 'prot'))]
    for d in('.','sub','nosuch','""','srcp.pin'):
        for o in('','-recursive -full','-dbtype prot -full -verbosity 3','-dbtype nucl -verbosity 1','-full -verbosity 4 -recursive'): c.append(b+'-dir %s %s'%(d,o))
    A=['TITLE x\nDBLIST srcp\n','#\n\nDBLIST srcp\nNSEQ 3\nLENGTH 7\nGILIST g\n','DBLIST srcp\nFIRST_OID 1\nLAST_OID 3\nNSEQ 3\n','DBLIST srcp\nFIRST_OID 1\nLAST_OID 3\nNSEQ 9\n','DBLIST srcp\nFIRST_OID 1\n','DBLIST srcp\nOIDLIST nosuch.msk\n','DBLIST srcp\nGILIST\nFOO 1\nNSEQ x\nLENGTH y\nMAXOID -\n','DBLIST srcp nosuch\n','DBLIST srcp\nTAXIDLIST g\nMAXLEN 5\nMEMB_BIT 1\nSTATS_NSEQ 5\nSTATS_TOTLEN 77\nMASKLIST z\n','TITLE\n','   \n\t\n','DBLIST srcp\r\nTITLE a\r\n','DBLIST a\n','DBLIST srcp rawp\nLENGTH 99999999999999999999\nNSEQ 99999999999\n','DBLIST srcp\nGILIST g.gil\nOIDLIST g.gil\nNSEQ 1\nLENGTH 5\nMAXOID 2\n','','DBLIST a.b "sub/prot"\n']
    for a in A:
        f={'a.pal':a.encode(),'g':b'5\n','g.gil':b''}
        c+=[(b+'-db a -dbtype prot -verbosity 3 '+o,f,False) for o in('','-full','-legacy')]+[(b+'-db "a srcp" -full',f,False)]
    c+=[(b+'-db srcp -legacy -verbosity 3 -full',{'srcp.ptm':b'','srcp.pxx':b'','srcp.xtm':b'x'},False)]
    c+=[b+o for o in('','-help','-h','-version','-db srcp -dir .','-db srcp -recursive','-db srcp -full -stride 2','-db srcp -verbosity 5','-db srcp -verbosity x','-db nosuch','-db "srcp nosuch"','-db "srcp srcn"','-db "srcp rawp" -dbtype prot -full -verbosity 4','-db srcp -random 0 -verbosity 4','-db srcp -random -5','-db srcp -ends 0 -verbosity 4','-db srcp -ends -3 -verbosity 4','-db srcp -ends 2000 -verbosity 3','-db srcp -stride 100000 -verbosity 4','-db srcp -stride x','-db srcp.pin -full','-db ./srcp -full','-db sub/prot -full -verbosity 4','-verbosity 0')]
    c+=[(b+o,{},True) for o in('-db srcp -logfile l -full','-db srcp -logfile l -full -verbosity 4','-db srcp -logfile /nosuch/x')]
    return c
def profile(dbs,tax):
    import json,os
    S=json.load(open(sys.argv[1]+'/bd/smp.json')); T=S['variants']; B=S['bin']; r=random.Random(9); b='makeprofiledb -in l '; c=[]
    def a(files,opts,extra={},b=b,ext='.smp',sep='\n'): c.append((b+opts,dict({'l':sep.join('smp/'+f+ext for f in files).encode()+b'\n'},**extra),True))
    types=('','-dbtype delta','-dbtype cobalt')
    for v,fs in T.items():
        for t in types: a(fs[:1],'-out o '+t)
        a(['plain']+fs,'-out o'); a(['plain']+fs+['plain2'],'-out o -dbtype delta -obsr_threshold 0'); a(fs+['plain1'],'-out o -title "x y"')
        a(fs,'-out o -dbtype delta -exclude_invalid false -obsr_threshold 0'); a(fs,'-out o -force -threshold 11'); a(fs,'-out o -index false -blastdb_version 4')
        a(['cd']+fs,'-out o -dbtype delta')
        if set(fs)<=set(B): a(fs,'-out o -binary',ext='.bin'); a(fs,'-out o -binary -dbtype delta -obsr_threshold 1',ext='.bin')
    a(['plain'],'-out o -binary'); a(['plain'],'-out o',ext='.bin')
    M=['m%d'%k for k in range(12)]
    for t in types+('-dbtype rps',):
        for n in(12,1,5):
            for v in('1','2','3','5','11','12','13','0','-1','x','100000'): a(M[:n],'-out o -max_smp_vol %s %s'%(v,t))
        for x in('','-out sub/o','-out new/dir/o','-out srcp','-out smp','-title ttt','-blastdb_version 4 -out o','-blastdb_version 5 -out o','-blastdb_version 6 -out o','-index 0 -out o','-index true -out o','-index maybe -out o','-taxid 9606 -out o','-taxid 0 -out o','-taxid -1 -out o','-taxid 5 -taxid_map t -out o','-taxid_map nosuch -out o','-taxid_map t -out o','-taxid_map t -out o -max_smp_vol 2','-logfile lg -out o','-logfile lg -out o -max_smp_vol 2','-logfile /nosuch/lg -out o','-obsr_threshold 8 -out o','-obsr_threshold 11.5 -out o','-obsr_threshold 100 -out o','-scale 10 -out o','-threshold 5 -out o','-threshold 0 -out o','-threshold 1000 -out o','-threshold -3 -out o','-threshold x -out o','-force -threshold 8 -out o'):
            a(M[:4],x+' '+t,{'t':b'gnl|CDD|1000 77\nCDD:1001 78\nx\n\n1003 79\nlcl|loc 5\n'})
    for x in('-gapopen 9 -gapextend 2','-gapopen 11 -gapextend 1','-gapopen 1 -gapextend 1','-gapopen 10','-gapextend 2','-scale 1','-scale 10.3','-scale 0','-scale 200','-scale -5','-matrix BLOSUM80','-matrix BLOSUM45','-matrix BLOSUM50','-matrix BLOSUM90','-matrix PAM30','-matrix PAM70','-matrix PAM250','-matrix blosum62','-matrix NOSUCH','-matrix BLOSUM45 -gapopen 14 -gapextend 2'):
        for v in('freq','freqnp','plain','noparams','nogap','gapopen','freqb45'): a([v],'-out o '+x); a([v,'plain1','freq1'],'-out o '+x)
    for s in(' ','\t','\r\n','\n\n',' \t \n '): a(M[:3],'-out o',sep=s)
    for x in(b'',b'\n',b'nosuch\n',b'smp/m0.smp nosuch\n',b'smp\n',b'bad.smp\n',b'empty\n',b'cut.smp\n',b'smp/m0.smp cut.smp smp/m1.smp',b'l\n'):
        f={'l':x,'bad.smp':b'hello','empty':b'','cut.smp':b'PssmWithParameters ::= {\n pssm { isProtein TRUE,\n numRows 28,'}
        for t in types: c.append((b+'-out o '+t,f,True)); c.append((b+'-out o -max_smp_vol 1 '+t,f,True)); c.append((b+'-out o -binary '+t,f,True))
    a(M[:2],'-out o -max_smp_vol 1',{'o.rps':b'x','o.00.rps':b'','o.01.loo':b'','o.02.aux':b'','o.04.aux':b'','o.pal':b'TITLE x\nDBLIST q\n'}); a(M[:2],'',{'l.rps':b''})
    c+=[('makeprofiledb '+x,{'stdin':b'smp/m0.smp\nsmp/m1.smp\n','l':b'smp/m0.smp\n'},True) for x in('','-help','-h','-version','-in - -out o','-in -','-in - -title x','-out o','-in nosuch -out o','-in l -out /nosuch/dir/o','-in l -out o extra','-in l -bad','-in l -out o -dbtype x','-in l -out ""','-in l -title "" -out o')]
    return c
def c2b(dbs,tax):
    r=random.Random(11); c=[]; A='-masking_algorithm %s -masking_options "%s" '
    F=['>a\nACGTacgtNNnnACGT\n','>a\nACGT\n','>a\nacgt\n>b\nACGT\n>c\nAcGtAc\n','>gi|5|ref|NM_000001.1| t\nACGTacgt\nacgtACGT\n','>lcl|x y z\nMKVLAAGIvvvllmKKK\n','>x\nACGTTTTnnnnacgt--acgt-ACGT\n','>\nacgtACGT\n','ACGTacgt\n','','\n\n','>a\n','>a\n\n>b\nacgt\n','>a desc\n0 - 5\n7-10\n','>a\n3 - 4\nACGTacgt\n5-9\n','>a\n5\n','>a\n5 x 6\n','>a\n5-x\n','>a\n-5-6\n','>a\n4294967295 - 4294967296\n','>a\n9 - 3\n4294967295-0\n','>a\r\nacgtACGT\r\nACgt\r\n','>a\nACGT;acgt\n#acgt\nacgt\n!x\nac','>a\n>?100\nacgt\nAC>?\n','>a\n>?unk100\nACgtAC\n','>a\nacgt*acgt1acgt\n','>a\nacgt acgt\tAC gt\n','>gnl|db|id desc\nacgtAAAA\n>sp|P01234|X_HUMAN y\nmmkkAAAA\n>P01234.1 z\nkkkk\n>1ABC_A\nkk\n>a|b|c\nmm\n>gb|AAA12345.1\nkk\n','>a:3-9 d\nacgtACGTacgt\n','>q\xe9\nacgt\n','>x\x01y\nacgtAC\n','>a\n'+'acgtACGTAC'*3000+'\n','>'+'i'*80+' t\nacgt\n','>gi|x\nacgt\n','>a\nAAAA\nacgt\n>a\nacgt\n','>a\nACGTxxxxACGTeeFFIi\n']
    for _ in range(60):
        s=''
        for k in range(r.randint(1,5)):
            s+='>%s %s\n'%(r.choice(['s%d'%k,'lcl|s%d'%k,'gi|%d'%(k+5),'ref|NP_00000%d.1|'%k,'gnl|x|%d'%k]),r.choice(['','title','a [organism=Homo] b']))
            for _ in range(r.randint(0,4)):
                a=r.choice(['ACGT','ACGTN','ARNDCQEGHILKMFPSTWYV']); l=''.join(r.choice([x.lower(),x][r.random()<.5] for x in r.choices(a,k=r.randint(1,9))) for _ in range(1)) if 0 else ''
                while len(l)<r.randint(1,80):
                    q=''.join(r.choices(a,k=r.randint(1,25))); l+=q.lower() if r.random()<.4 else q
                if r.random()<.12: l=r.choice(['%d - %d'%(r.randrange(50),r.randrange(90)),'3-7',l+'-',l+'-----'+l])
                s+=l+'\n'
        F.append(s)
    for k,s in enumerate(F):
        for f in('','-outfmt maskinfo_asn1_bin','-outfmt maskinfo_xml','-outfmt interval','-outfmt maskinfo_asn1_text -out o'):
            for p in('','-parse_seqids '):
                c.append(('convert2blastmask -in f %s%s %s'%(p,A%(['seg','dust','other','repeat','WindowMasker','not_set','x y'][k%7],['','default','-window 3 <x>'][k%3]),f),{'f':s.encode('latin1')},f.endswith('o')))
    c+=[('convert2blastmask '+x,{'stdin':b'>a\nacgtAC\n','f':b'>a\nacgtAC\n'},True) for x in('','-help','-h','-version','-in f',A%('seg',''),'-in f '+A%('',''),'-in nosuch '+A%('seg','a'),'-in f -out /nosuch/x '+A%('seg','a'),'-in f -outfmt fasta '+A%('seg','a'),'-in f -out f '+A%('seg','a'),'-in f extra '+A%('seg','a'),'-in f -out o -outfmt interval '+A%('seg','a'))]
    return c
FM=['interval','fasta','seqloc_asn1_bin','seqloc_asn1_text','seqloc_xml','maskinfo_asn1_bin','maskinfo_asn1_text','maskinfo_xml']
NUC=['>a\nACGTacgtNNnnACGT\n','>a\n'+'A'*80+'\n','>a\n'+'N'*100+'\n','>a\n'+'N'*70+'ACACACACACACACACACACACACACACACACAC'+'N'*90+'TTTTTTTTTTTTTTTTTTTTTTTTT'+'N'*3+'GATTACA'*9+'\n','>a\nN'+'ACG'*30+'N'*65+'\n>b\n'+'ACG'*30+'N'*64+'ACG'*30+'\n','','>a\n','>a\n\n>b\nACGT\n','ACGTACGT\n','>\n'+'CA'*40+'\n','>a\nAC\n>b\nA\n>c\nACG\n','>a b c\r\n'+'tttttttttttttttttttttttttttttttttttttta'*3+'\r\n','>gi|5|ref|NM_000001.1| t\n'+'AT'*50+'\n>gnl|a|b\n'+'AT'*50+'\n>a|b|c\n'+'AT'*50+'\n','>q\nMKVLAAGIvvvllmKKKEFILPQ\n','>q\n'+'RYKMSWBDHVN'*20+'\n','>q\n'+'ACGU'*20+'UUUUUUUUUUUUUUUUUUUUU\n','>q\nAC-GT--'+'T'*40+'---'+'T'*30+'\n>?100\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n','>q\n'+'A*1'*10+'\n','>q\xe9\n'+'T'*50+'\n','>x\x01y\n'+'T'*50+'\n']
def rnuc(r):
    s=''
    for k in range(r.randint(1,4)):
        q=''
        for _ in range(r.randint(1,12)):
            z=r.random(); u=''.join(r.choices('ACGT',k=r.randint(1,4)))
            q+=u*r.randint(3,30) if z<.4 else ''.join(r.choices('ACGT',k=r.randint(1,150))) if z<.75 else 'N'*r.choice([1,2,10,63,64,65,66,100]) if z<.93 else ''.join(r.choices('RYKMNSW',k=3))
            if r.random()<.2: q=q.lower()
        s+='>%s %s\n'%(r.choice(['s%d'%k,'lcl|s%d'%k,'gi|%d'%(k+5),'ref|NM_00000%d.1|'%k,'gnl|x|%d'%k]),r.choice(['','title','a [organism=Homo] b']))+'\n'.join(q[i:i+60] for i in range(0,len(q),60))+'\n'
    return s
def comm(p): return [(p+' '+x,{'stdin':b'>a\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n'},True) for x in('','-help','-h','-xmlhelp','-version','-in nosuch','-out /nosuch/x','-in wm/g0.fa extra','-bad','-in','-outfmt x','-infmt x','-infmt blastdb','-infmt blastdb -in nosuch','-infmt blastdb -in prot','-infmt blastdb -in nuc','-in smp','-in wm/g0.fa -out wm/g0.fa','-in "" ','-out ""')]
def dust(dbs,tax):
    r=random.Random(21); c=comm('dustmasker'); X=FM+['acclist']
    for k,s in enumerate(NUC+[rnuc(r) for _ in range(120)]):
        e=s.encode('latin1')
        for o in X if k<len(NUC) or k%6==0 else r.sample(X,2):
            for p in('','-parse_seqids '): c.append(('dustmasker -in f %s-outfmt %s%s'%(p,o,' -out o' if o[-3:]=='bin' or r.random()<.2 else ''),{'f':e},True))
        c.append(('dustmasker -in f -hard_masking -outfmt fasta',{'f':e},False))
        for _ in range(4): c.append(('dustmasker -in f -outfmt %s -window %d -level %d -linker %d'%(r.choice(['interval','acclist','fasta -hard_masking']),r.choice([64,8,7,65,20,100,0,-1,12,40]),r.choice([20,2,1,64,65,10,30,-5]),r.choice([1,1,0,5,32,33,10])),{'f':e},False))
    for g in range(6): c+=['dustmasker -in wm/g%d.fa -outfmt %s'%(g,o) for o in X]+['dustmasker -in wm/g%d.fa -window %d -level %d -linker %d'%(g,w,l,k) for w,l,k in((64,20,1),(32,10,4),(8,2,32),(64,64,1),(50,5,7),(63,3,1))]
    for k in dbs:
        n,t=k.split('|')
        c+=['dustmasker -infmt blastdb -in %s %s-outfmt %s'%(n,p,o) for o in X for p in('','-parse_seqids ')]
    c+=['dustmasker -hard_masking -in wm/g0.fa','dustmasker -hard_masking -in wm/g0.fa -outfmt acclist','dustmasker -in wm/g0.fa -window x','dustmasker -in wm/g0.fa -infmt ""']
    return c
def rprot(r):
    s=''
    for k in range(r.randint(1,4)):
        q=''
        for _ in range(r.randint(1,10)):
            z=r.random(); u=''.join(r.choices('ARNDCQEGHILKMFPSTWYV',k=r.randint(1,3)))
            q+=u*r.randint(3,20) if z<.35 else ''.join(r.choices('ARNDCQEGHILKMFPSTWYV',k=r.randint(1,120))) if z<.8 else 'X'*r.randint(1,30) if z<.93 else ''.join(r.choices('BZUOJ*',k=3))
            if r.random()<.2: q=q.lower()
        s+='>%s %s\n'%(r.choice(['s%d'%k,'lcl|s%d'%k,'gi|%d'%(k+5),'ref|NP_00000%d.1|'%k,'sp|P0123%d|X_HUMAN'%k]),r.choice(['','title','a [organism=Homo] b']))+'\n'.join(q[i:i+60] for i in range(0,len(q),60))+'\n'
    return s
def seg(dbs,tax):
    r=random.Random(22); c=comm('segmasker')
    for k,s in enumerate(NUC+['>a\nM\n','>a\n'+'S'*12+'\n','>a\n'+'S'*11+'\n','>a\n'+'X'*50+'\n','>a\nMKV-LL--SSSSSSSSSSSSSSSSSSSSSS\n']+[rprot(r) for _ in range(150)]):
        e=s.encode('latin1')
        for o in FM if k<len(NUC) or k%6==0 else r.sample(FM,2):
            for p in('','-parse_seqids '): c.append(('segmasker -in f %s-outfmt %s%s'%(p,o,' -out o' if o[-3:]=='bin' or r.random()<.2 else ''),{'f':e},True))
        for _ in range(4): c.append(('segmasker -in f -window %s -locut %s -hicut %s'%(r.choice(['12','12','0','1','2','5','25','60','-1']),r.choice(['2.2','1','1.5','3','0','-1','2.5','1e1']),r.choice(['2.5','2.2','3','4','0','1','3.75'])),{'f':e},False))
    for k in dbs:
        n,t=k.split('|')
        c+=['segmasker -infmt blastdb -in %s %s-outfmt %s'%(n,p,o) for o in FM for p in('','-parse_seqids ')]
        c+=['segmasker -infmt blastdb -in %s -window %d -locut %s -hicut %s'%(n,w,a,b) for w,a,b in((25,3.0,3.3),(45,3.4,3.75),(8,1.5,2))]
    c+=['segmasker -in wm/g0.fa','segmasker -in wm/g0.fa -window x','segmasker -in wm/g0.fa -locut x']
    return c
def win(dbs,tax):
    r=random.Random(23); c=[x for x in comm('windowmasker')]; c+=[('windowmasker -ustat wm/c1_0.obinary '+x[0].split(' ',1)[1],x[1],x[2]) for x in comm('w')]; c+=[('windowmasker -mk_counts '+x[0].split(' ',1)[1],x[1],x[2]) for x in comm('w')]; c+=[('windowmasker -convert '+x[0].split(' ',1)[1],x[1],x[2]) for x in comm('w')]
    S=['ascii','binary','oascii','obinary']; w='windowmasker '
    C=['1_0','2_0','3_0','3_5','4_9','4_0','5_0','0_0']
    a=lambda x:c.append((w+x,{},True))
    # counts
    for g in range(6):
        for f in S:
            for o in('','-out o '):
                a('-mk_counts -in wm/g%d.fa -sformat %s -smem 4 %s'%(g,f,o))
            for u in(1,2,3,4,6,8,10,11): a('-mk_counts -in wm/g%d.fa -sformat %s -unit %d -smem %d -out o'%(g,f,u,r.choice([1,2,8,64,0,-1,65537])))
            for _ in range(6):
                x=''
                if r.random()<.4: x+='-t_low %d '%r.choice([1,2,5,30])
                if r.random()<.4: x+='-t_high %d '%r.choice([3,10,100,700])
                for z in('t_low_pct','t_extend_pct','t_thres_pct','t_high_pct'):
                    if r.random()<.2: x+='-%s %s '%(z,r.choice(['0','50','90.5','99','99.9','100']))
                if r.random()<.3: x+='-mem %d '%r.choice([1,1,2,100])
                if r.random()<.3: x+='-genome_size %d '%r.choice([1,1000,100000,1000000,0])
                if r.random()<.3: x+='-meta "%s" '%r.choice(['x','a: b','##','note:z',''])
                if r.random()<.3: x+='-%s wm/ids%d '%(r.choice(['ids','exclude_ids']),r.randrange(4))
                a('-mk_counts -in wm/g%d.fa -sformat %s -smem 4 %s%s'%(g,f,x,r.choice(['','-out o'])))
    for x in('-in wm/list -fa_list T','-in wm/list -fa_list true -unit 8 -out o','-in wm/list2 -fa_list T','-in nosuch -fa_list T','-in wm/g1.fa,wm/g2.fa','-in wm/g1.fa,,wm/g2.fa -unit 8','-in wm/g0.fa -ids wm/ids1 -exclude_ids wm/ids2','-in wm/g0.fa -ids nosuch','-in wm/dup.fa -checkdup T -unit 8 -out o','-in wm/dup.fa -checkdup T -unit 8 -out o -exclude_ids wm/ids3','-in wm/g4.fa -checkdup T -unit 9 -out o','-in wm/dup.fa,wm/dup.fa -checkdup T -unit 8 -out o','-in wm/g0.fa -unit 0','-in wm/g0.fa -unit 17','-in wm/g0.fa -mem 0','-in wm/g0.fa -t_low 0','-in wm/g0.fa -t_low_pct 101','-in wm/g0.fa -unit 12 -out o','-in wm/g0.fa -unit 12 -out o -mem 1','-in wm/g3.fa -unit 13 -out o -sformat obinary -smem 32','-in wm/g3.fa -unit 12 -mem 3 -out o -sformat oascii -smem 16','-in wm/g3.fa -unit 14 -mem 300 -out o','-in wm/g0.fa -out /nosuch/x','-in wm/g0.fa -ustat wm/c1_0.ascii','-in wm/g0.fa -outfmt fasta','-in wm/g0.fa -dust T','-in wm/g0.fa -convert','-in wm/g0.fa -window 4','-in wm/g0.fa -parse_seqids','-in wm/g0.fa -text_match F -ids wm/ids1'): a('-mk_counts '+x)
    for k in dbs:
        n,t=k.split('|')
        if t=='nucl' or r.random()<.2:
            a('-mk_counts -infmt blastdb -in %s'%n); a('-mk_counts -infmt blastdb -in %s -sformat obinary -out o -smem 1'%n); a('-mk_counts -infmt blastdb -in %s -unit 4 -exclude_ids wm/ids2'%n)
            a('-ustat wm/c3_0.obinary -infmt blastdb -in %s'%n); a('-ustat wm/c3_5.ascii -infmt blastdb -in %s -outfmt seqloc_asn1_text -parse_seqids'%n); a('-ustat wm/c3_5.binary -infmt blastdb -in %s -dust T -outfmt maskinfo_asn1_text'%n)
            I=[y for rw in dbs[k] for y in(rw[1],rw[5].split(' ')[0],rw[2]) if y not in('N/A','')]; I=r.sample(I,min(4,len(I)))+['nosuch','|','a||b','']
            f='\n'.join(I[:-1])+'\n'
            for tm in('T','F'):
                for e in('ids','exclude_ids'): c.append((w+'-ustat wm/c3_5.binary -infmt blastdb -in %s -%s I -text_match %s'%(n,e,tm),{'I':f.replace('|\n','\n',1).replace('\n\n','\n').encode()},True))
    # conversion
    for n in C:
        for f in S:
            for g in S:
                a('-convert -in wm/c%s.%s -sformat %s -smem 4 -out o'%(n,f,g))
            a('-convert -in wm/c%s.%s -sformat %s'%(n,f,r.choice(['ascii','oascii']))); a('-convert -in wm/c%s.%s -sformat %s -smem %s -meta "new" -out o'%(n,f,r.choice(S),r.choice(['1','0','70000','512'])))
    # masking
    for n in C:
        g=n[0]
        for f in S:
            for o in FM: a('-ustat wm/c%s.%s -in wm/g%s.fa -outfmt %s%s%s'%(n,f,g,o,r.choice(['',' -parse_seqids']),r.choice([' -out o',' -out o',''])))
            a('-ustat wm/c%s.%s -in wm/g%d.fa -dust T'%(n,f,(int(g)+1)%6)); a('-ustat wm/c%s.%s -in wm/g%s.fa -dust T -dust_level %d'%(n,f,g,r.choice([2,10,30,64,100])))
            for _ in range(12):
                x=''
                for z,v in(('window',[1,4,5,9,10,12,20,100,255,256,260]),('t_extend',[0,1,3,10,60]),('t_thres',[1,5,20,100]),('set_t_high',[1,10,500]),('set_t_low',[1,3,10]),('t_high',[1,5,20,600]),('t_low',[1,2,4,20])):
                    if r.random()<.22: x+='-%s %d '%(z,r.choice(v))
                for z in('t_low_pct','t_extend_pct','t_thres_pct','t_high_pct'):
                    if r.random()<.15: x+='-%s %s '%(z,r.choice(['0','50','90.5','99','99.9','100']))
                if r.random()<.15: x+='-dust T '
                if r.random()<.15: x+='-%s wm/ids%d '%(r.choice(['ids','exclude_ids']),r.randrange(4))
                if r.random()<.1: x+='-parse_seqids '
                a('-ustat wm/c%s.%s -in wm/g%d.fa %s'%(n,f,r.randrange(6),x))
    for k,s in enumerate(NUC):
        for f in S: c.append((w+'-ustat wm/c3_0.%s -in f%s -outfmt %s'%(f,r.choice(['',' -dust T']),r.choice(['interval','fasta','seqloc_asn1_text'])),{'f':s.encode('latin1')},True))
        c.append((w+'-mk_counts -in f',{'f':s.encode('latin1')},False)); c.append((w+'-mk_counts -in f -unit 3 -sformat obinary',{'f':s.encode('latin1')},False))
    for x in('-ustat nosuch -in wm/g0.fa','-ustat "" -in wm/g0.fa','-ustat smp -in wm/g0.fa','-ustat wm/g0.fa -in wm/g0.fa','-ustat wm/ids0 -in wm/g0.fa','-ustat wm/c1_0.ascii -in wm/g0.fa -checkdup T','-ustat wm/c1_0.ascii -in wm/g0.fa -mem 5','-ustat wm/c1_0.ascii -in wm/g0.fa -convert','-in wm/g0.fa','-ustat wm/c1_0.ascii -in wm/g0.fa -window 0','-ustat wm/c1_0.ascii -in wm/g0.fa -text_match F -ids wm/ids1','-ustat wm/c1_0.ascii -in wm/g0.fa -ids wm/ids1 -exclude_ids wm/ids1','-convert -in wm/c1_0.ascii -t_low 4','-convert -in wm/c1_0.ascii -out o -sformat x','-convert -in smp','-convert -in wm/g0.fa','-convert -in wm/ids0'): a(x)
    # damaged count files
    import os; W=os.environ.get('WM','')
    if W:
        for n in('1_0','3_5'):
            for f in S:
                b=open(W+'/c%s.%s'%(n,f),'rb').read()
                for z in range(40):
                    q=bytearray(b); k=r.random()
                    if k<.4: q=q[:r.choice([r.randrange(len(q)),r.randrange(300),len(q)-r.randrange(1,20)])]
                    elif k<.7: q[r.randrange(min(len(q),r.choice([12,100,400])))]=r.choice(b'\0\1\x30\x39#>\n \xff:.')
                    elif f in('ascii','oascii'):
                        l=bytes(q).split(b'\n'); i=r.randrange(len(l)) if r.random()<.5 else r.choice([j for j,y in enumerate(l) if y[:2]==b'##' or y[:1]==b'>'] or [0])
                        l[i]=r.choice([b'',b'x',b'##pct:',b'##pct: x y',b'##pct: 5 99.99',b'>t_low 5',b'>t_high 0x10',b'>t_extend',b'-1 -1',b'ff 3 4',b'##note:',b'##note:q',b'##windowmasker-statistics-algorithm-version:2.3.4',b'##windowmasker-statistics-algorithm-version:2.x.4',b'##windowmasker-statistics-algorithm-version:2.3.',l[i]+b' ',l[i][:-1]]); q=b'\n'.join(l)
                    else: q=q[:r.randrange(len(q))]+bytes(r.choices(range(256),k=r.randint(1,9)))+q[r.randrange(len(q)):]
                    c.append((w+'-ustat D%d.%s -in wm/g1.fa'%(z,f),{'D%d.%s'%(z,f):bytes(q)},False)); c.append((w+'-convert -in D%d.%s'%(z,f),{'D%d.%s'%(z,f):bytes(q)},False))
    return c
MV=['mv/mp40|prot','mv/mp413|prot','mv/mn40|nucl','mv/mn413|nucl','mv/mp50|prot','mv/mp513|prot','mv/mn50|nucl','mv/mn513|nucl']
STD=('','-help','-h','-version','-xmlhelp','-bad','-db','x')
def path(dbs,tax):
    c=['blastdb_path '+x for x in STD]
    for k in [*dbs,*MV,'nosuch|prot','nosuch|nucl','/nosuch/x|prot','|nucl','srcp.pin|prot','./srcp|prot','"srcp rawp"|prot','"\\"srcp\\" rawp"|prot','sub|prot','sub/|prot','srcp.pdb|prot','*|prot','mv/mp40.00|prot']:
        n,t=k.split('|')
        for x in('','-dbtype %s'%t,'-dbtype %s'%('nucl' if t=='prot' else 'prot')):
            for y in('','-getvolumespath'): c.append('blastdb_path -db %s %s %s'%(n or '""',x,y))
        c.append(('blastdb_path -db %s -dbtype %s -getvolumespath -out o'%(n or '""',t),{},True)); c.append(('BLASTDB=sub:mv blastdb_path -db %s -dbtype %s -out o'%(n.replace('mv/','').replace('sub/','') or '""',t),{},True))
    c+=['blastdb_path -dbtype x -db srcp','blastdb_path -db srcp -dbtype prot -out /nosuch/x','blastdb_path -db srcp extra']
    return c
def convert(dbs,tax):
    b='blastdb_convert '; c=[(b+x,{},True) for x in STD]
    for k in [*dbs,*MV]:
        n,t=k.split('|'); a=b+'-in %s -dbtype %s '%(n,t)
        for x in('-out o','-out sub/o','-out new/dir/o -new_index','-out o -update_timestamp','-out %s'%n,'-out o -logfile l','-out ./%s'%n,'-out o -map_size 100000','-out o -map_size 3000000 -new_index'): c.append((a+x,{},True))
        c.append(('NONDFLT=1 '+a+'-out o',{},True)); c.append((b+'-in %s -out o'%n,{},True)); c.append((a+'-out sub/prot',{},True))
    A={'dup.pal':b'TITLE x\nDBLIST seqp seqp sub/seqp\n','two.pal':b'TITLE x\nDBLIST dup srcp\n','oid.pal':b'DBLIST mv/mp40.00\nOIDLIST x\n','v.pal':b'# c\r\nTITLE t\r\nDBLIST mv/mp40.00 mv/mp40.02\r\nNSEQ 5\r\n','w.pal':b'TITLE t\nDBLIST mv/mp40.00 mv/mp413.03\nLENGTH 7','x.pal':b'TITLE t\nDBLIST seqp\n','y.pal':b'TITLE mydb\nDBLIST mv/mp40.00 mv/mp413.00\n','noidx.nal':b'TITLE a\nDBLIST f555 f556\n'}
    for n in A:
        for x in('-out o','-out o -new_index','-out o -logfile sub/l -update_timestamp','-out sub/o'):
            c.append((b+'-in %s -dbtype %s %s'%(n[:-4],'prot' if n[-3]=='p' else 'nucl',x),A,True))
    c+=[(b+x,{},True) for x in('-in nosuch -out o','-in seqp','-in seqp -out ""','-in seqp -out /nosuch/x','-in seqp -out o -logfile /nosuch/l','-in seqp -out o -map_size 0','-in seqp -out o -map_size -1','-in seqp -out o -map_size x','-in "seqp nrshort" -out o','-in "seqp test_v4" -out o -new_index','-in "mv/mp40 mv/mp413" -out o','-in "mv/mp40.00 mv/mp40.01" -out o','-in seqp.pin -out o','-in "" -out o','-in seqp -out srcp','-in seqp -out srcp -logfile l','-in seqp -out o.x','-in seqp -out o/','-in seqp -out n/o/','-in seqp -out sub/','-in rps/x -out o')]
    return c
def copy(dbs,tax):
    b='blastdbcp '; r=random.Random(11); c=[(b+x,{},True) for x in STD]
    for k in [*dbs,*MV]:
        n,t=k.split('|'); a=b+'-db %s -dbtype %s -out o '%(n,t); rows=dbs.get(k)
        if rows is None: rows=[[str(i),'','','','','%s%d'%(t[0],i)] for i in range(150)]
        ids=[x for y in rows for x in(y[1],y[5].split(' ')[0]) if x not in('N/A','')]; gis=[y[2] for y in rows if y[2].isdigit()]
        for x in('','-blastdb_version 4','-blastdb_version 5','-skip_gis','-title "a t" -logfile l','-membership_bits -copy_only pdb -target_only'): c.append((a+x,{},True))
        c.append((b+'-db %s -out sub/o'%n,{},True)); c.append((b+'-db %s -out new/dir/o -dbtype guess'%n,{},True))
        if r.random()<.5: c.append((a+'-max_file_sz %s'%r.choice(['5KB','20KB','100000']),{},True))
        f=lambda l,m,e: '\n'.join(r.sample(l,min(m,len(l)))+e).encode()
        F={'g':f(gis,5,['7']),'g2':f(gis,60,[]),'i':f(ids,5,['nosuch']),'i2':f(ids,80,[])+b'\n'}
        for x in('-gilist g','-gilist g2 -target_only','-gilist g2 -membership_bits','-seqidlist i','-seqidlist i -target_only','-seqidlist i2','-seqidlist i2 -target_only -membership_bits','-seqidlist i2 -blastdb_version 4','-seqidlist i2 -blastdb_version 5 -logfile l','-gilist g2 -blastdb_version 5 -skip_gis','-gilist g2 -copy_only refseq','-seqidlist i2 -copy_only swissprot -target_only','-seqidlist i2 -copy_only pdb -membership_bits -logfile l','-gilist g2 -title x -logfile l','-seqidlist i -max_file_sz 3KB'): c.append((a+x,F,True))
    F={'g':b'','x':b'x\n','i':b'P01013\ngi|129295\n|||\n','b':b'\xff\xff\xff\xff\0\0\0\2\0\0\0\5\0\0\0\7'}
    c+=[(b+x,F,True) for x in('-db srcp','-db nosuch -out o','-db nosuch -out srcp','-db srcp -out srcp','-db srcp -out o -max_file_sz 4GiB','-db srcp -out o -max_file_sz x','-db srcp -out o -max_file_sz 0','-db srcp -out o -blastdb_version 3','-db srcp -out o -copy_only x','-db srcp -out o -gilist g','-db srcp -out o -gilist x','-db srcp -out o -seqidlist i','-db srcp -out o -gilist b','-db seqp -out o -gilist b','-db srcp -out o -gilist g -seqidlist i','-db srcp -out o -gilist nosuch','-db srcp -out o -seqidlist nosuch -logfile l','-db srcp -out ""','-db srcp -out /nosuch/x','-db srcp -out /nosuch/x -logfile l','-db nosuch -out o -logfile l','-db srcp -out o -logfile /nosuch/l','-db "srcp rawp" -out o','-db "test_v4 test_v5" -out o','-db srcp -out o -logfile l -max_file_sz x','-db srcp -out o -seqidlist test.seqidlist.bsl','-db seqp -out o -seqidlist prot345.sil.bsl','-db seqp -out o -gilist prot345b.gil -target_only','-db seqp_v5 -out o -seqidlist prot345.sil')]
    return c
def cluster(dbs,tax):
    b='makeclusterdb '; r=random.Random(12); c=[(b+x,{},True) for x in STD]
    for k in [*dbs,*MV]:
        n,t=k.split('|'); a=b+'-db %s -dbtype %s '%(n,t); rows=dbs.get(k)
        if rows is None: rows=[[str(i),'%s%d'%(t[0],i),'','','','lcl|%s%d'%(t[0],i)] for i in range(150)]
        ids=[y[1] for y in rows if y[1] not in('N/A','')]; full=[y[5].split(' ')[0] for y in rows if y[1] not in('N/A','')]
        def mk(ids,m,extra,sep):
            l=[]; I=ids[:]; r.shuffle(I); I=I[:60]
            while I:
                ref=I.pop(); mem=[ref]+[I.pop() for _ in range(min(len(I),r.choice([0,0,1,3,9])))]
                if r.random()<extra: mem.append('nosuch%d'%r.randrange(9))
                if r.random()<extra and ids: mem.append(r.choice(ids))
                if r.random()<extra/2: ref='gone%d'%r.randrange(9)
                for x in mem: l.append(sep.join([ref,x]+['99.5','x'][:r.choice([1,1,2])]))
            if extra and l: l+=r.sample(l,min(4,len(l)))
            return ('\n'.join(l)+m).encode()
        F={'c1':mk(ids,'\n',0,'\t'),'c2':mk(ids,'',.4,'\t'),'c3':mk(full,'\n\n  \nx\na b\n',.2,' '),'c4':mk([x.split('.')[0] for x in ids],'\n',.2,'\t')}
        for x in('-in c1 -out o','-in c2 -out o','-in c3 -out o','-in c4 -out o','-in c1','-in c2 -out o -title "a t" -logfile l','-in c2 -out sub/o -verbose','-in c1 -out o -max_file_sz 5KB','-in c2 -out %s'%n): c.append((a+x,F,True))
    F={'e':b'','x':b'a b c\n','p':b'p1\tp1\t1\np1\tp2\t1\np3  p4\t2\np5\tp5\t\n p6 p6 1\np7\tp7\t1\r\n'}
    c+=[(b+x,F,True) for x in('-in e -db srcp','-in x -db srcp -out o','-in nosuch -db srcp -out o','-db srcp -out o','-in p -db nosuch -out o','-in p -db srcp -out o','-in p -db rawp -out o','-in p -db srcp -out o -max_file_sz 4GiB','-in p -db srcp -out o -max_file_sz x','-in p -db srcp -out o -metadata_output_prefix z','-in p -db srcp -dbtype nucl -out o','-in p -db srcp -dbtype guess -out o','-in p -db srcp -out /nosuch/o','-in p -db srcp -out o -logfile /nosuch/l','-in p -db srcp -out srcp','-in p -db srcp -out ""')]
    return c
def cluster2(dbs,tax):
    # fewer than 24 clusters: std::sort keeps the order of equal ones
    r=random.Random(77); c=[]
    for k in dbs:
        n,t=k.split('|'); full=[(i,y[5].split(' ')[0]) for i,y in enumerate(dbs[k]) if y[1] not in('N/A','')]
        allids=[z for _,z in full]; multi=[y[5].split(' ')[0].split('|')[1] for y in dbs[k] if '|' in y[5]]
        if not allids: continue
        for z in range(8):
            ids=r.sample(multi or allids,min(len(multi or allids),r.choice([2,4,9])))+['gone1','gone2']; l=[]
            for _ in range(r.randint(3,20)):
                ref=r.choice(ids); l+=['%s\t%s\t1'%(ref,x) for x in[ref]+r.sample(multi or allids,min(3,len(multi or allids)))]
            c.append(('makeclusterdb -db %s -dbtype %s -in c -out o%d'%(n,t,z),{'c':('\n'.join(l)+'\n').encode()},True))
    return c
