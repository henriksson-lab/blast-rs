"""Makes the databases that tests/seqdb.rs reads: several volumes, taxonomy ids, masks and alias
files of every kind. Run by make_databases.sh in the output directory.
usage: make_search_databases.py <directory of NCBI's programs>"""
import os, random, struct, subprocess, sys
bindir = sys.argv[1]
r = random.Random(11)
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'make_fasta.py')).read().split('for name,prot in')[0])

def run(prog, *args):
    p = subprocess.run([os.path.join(bindir, prog), *args], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if p.returncode: sys.exit(f'{prog} {args}: {p.stdout.decode()}')

def write(name, text):
    with open(name, 'wb' if isinstance(text, bytes) else 'w') as f: f.write(text)

taxids = [9606, 10090, 7227, 562, 4932, 2, 32630, 1423, 0]
for t, prot in (('p', 1), ('n', 0)):
    dbtype = 'prot' if prot else 'nucl'
    letters = 'ACDEFGHIKLMNPQRSTVWY' if prot else 'ACGT'
    pool = ids(prot, 1100)
    for name, first, last in ((t + 'a', 0, 700), (t + 'b', 600, 1100)):
        recs = pool[first:last]
        with open(name + '.fa', 'w') as f, open(name + '.tax', 'w') as g:
            i = 0
            while i < len(recs):
                k = 1 if r.random() < .75 else r.randrange(2, 6)
                f.write('>' + '\x01'.join(f'{y} protein {i + j} [x]' for j, y in enumerate(recs[i:i + k])) + '\n')
                n = r.randrange(5, 60) if r.random() < .3 else r.randrange(60, 900)
                s = list(seq(letters, n))
                # runs that seg and dust mask, and ambiguities
                for _ in range(r.randrange(0, 3)):
                    p = r.randrange(n); q = min(n, p + r.randrange(10, 60))
                    s[p:q] = (r.choice(['PQ', 'S', 'AAT', 'G']) if prot else r.choice(['A', 'AC', 'T']))*60
                    del s[n:]
                if r.random() < .4:
                    for _ in range(r.randrange(1, 5)):
                        p = r.randrange(len(s)); q = min(len(s), p + r.choice([1, 1, 2, 5, 40]))
                        s[p:q] = r.choice('XBZUO' if prot else 'NNNRYKMSWBDHV') * (q - p)
                f.write(''.join(s) + '\n')
                for y in recs[i:i + k]:
                    parts = y.split('|')
                    if parts[0] == 'gi': parts = parts[2:]
                    acc = parts[1] or parts[2]
                    if parts[0] == 'pdb': acc = parts[1] + '_' + parts[2]
                    if parts[0] in ('gnl', 'prf', 'pir'): acc = '|'.join(parts)
                    if r.random() < .9: g.write(f'{acc} {r.choice(taxids)}\n')
                i += k
        masks = []
        for prog, opts in ((('segmasker', []), ('segmasker', ['-window', '20'])) if prot else (('dustmasker', []), ('dustmasker', ['-level', '10']))):
            out = f'{name}.mask{len(masks)}'
            run(prog, '-in', name + '.fa', '-parse_seqids', '-outfmt', 'maskinfo_asn1_bin', '-out', out, *opts)
            masks.append(out)
        # The second database has the algorithms in another order, so they get other ids.
        if name[1] == 'b': masks.reverse()
        for v in '45':
            size = ['-max_file_sz', '60000' if prot else '20000'] if name[1] == 'a' else []
            run('makeblastdb', '-in', name + '.fa', '-dbtype', dbtype, '-parse_seqids', '-hash_index', '-blastdb_version', v, '-title', f'{name} version {v}',
                '-out', name + v, '-taxid_map', name + '.tax', '-mask_data', ','.join(masks), '-mask_id', 'one,two' if v == '4' else 'one,three',
                '-mask_desc', 'first,second options', *size)
        # Without Seq-id indices or masks
        run('makeblastdb', '-in', name + '.fa', '-dbtype', dbtype, '-title', f'{name} plain', '-out', name + 'x')
    # Masks that never reach the end of a sequence, for hard masking: with those NCBI's programs hang (port/README.md)
    r_state = r.getstate()
    with open(t + 'm.fa', 'w') as f:
        for i, x in enumerate(open(t + 'a.fa').read().split('>')[1:]):
            f.write(f'>lcl|m{i}\n' + seq('ACDEFGHIKLMNPQRSTVWY' if prot else 'ACGT', 60) + x.split('\n')[1] + seq('ACDEFGHIKLMNPQRSTVWY' if prot else 'ACGT', 60) + '\n')
    r.setstate(r_state)
    run('segmasker' if prot else 'dustmasker', '-in', t + 'm.fa', '-parse_seqids', '-outfmt', 'maskinfo_asn1_bin', '-out', t + 'm.mask')
    run('makeblastdb', '-in', t + 'm.fa', '-dbtype', dbtype, '-parse_seqids', '-blastdb_version', '5', '-title', 'masks inside', '-out', t + 'm5', '-mask_data', t + 'm.mask', '-mask_id', 'one', '-mask_desc', 'first')
    allids = [x for y in pool for x in [y]]
    gis = sorted({int(y.split('|')[1]) for y in pool if y.startswith('gi|')})
    tis = sorted({int(y.split('|')[2]) for y in pool if y.startswith('gnl|ti|')})
    accs = []
    for y in pool:
        parts = y.split('|')
        if parts[0] == 'gi': parts = parts[2:]
        accs.append((parts[1] + '_' + parts[2]) if parts[0] == 'pdb' else '|'.join(parts) if parts[0] in ('gnl', 'prf', 'pir') else parts[1])
    write(t + '.ids', ''.join(x + '\n' for x in pool + accs + [a.split('.')[0] for a in accs if '.' in a] + [str(g) for g in gis[::5]] + ['nosuch', 'P00001', '999999999', 'gnl|BL_ORD_ID|7', 'gnl|BL_ORD_ID|700']))
    write(t + '.gil', ''.join(f'{g}\n' for g in r.sample(gis, len(gis) // 3)))
    write(t + '2.gil', ''.join(f'{g}\n' for g in sorted(r.sample(gis, len(gis) // 2))))
    b = sorted(r.sample(gis, len(gis) // 2))
    write(t + 'b.gil', struct.pack('>II', 0xffffffff, len(b)) + struct.pack(f'>{len(b)}I', *b))
    write(t + '.til', ''.join(f'{g}\n' for g in r.sample(tis, len(tis) // 2)))
    write(t + '.sil', ''.join(a + '\n' for a in r.sample(accs, 300)))
    write(t + '2.sil', ''.join(a + '\n' for a in sorted(r.sample(accs, 500))))
    write(t + '.txl', '9606\n562\n2\n77777\n')
    write(t + '2.txl', '10090\n9606\n')
    write(t + 'none.txl', '77777\n')
    for v in '45':
        for l in (t, t + '2'):
            run('blastdb_aliastool', '-seqid_file_in', l + '.sil', '-seqid_file_out', f'{l}{v}.bsl') if v == '5' else None
    # OID masks: the index of the last OID, then bits from the highest
    def oidmask(name, n, f):
        bits = bytearray((n + 31) // 32 * 4)
        for i in range(n):
            if f(i): bits[i // 8] |= 0x80 >> i % 8
        write(name, struct.pack('>I', n - 1) + bits)
    ext = f'.{t}al'
    def alias(name, **kw):
        write(name + ext, '# Alias file\n#\n' + ''.join(f'{k} {v}\n' for k, v in kw.items()))
    for v in '45':
        a, b, A = f'{t}a{v}', f'{t}b{v}', f'{t}al{v}_'
        vols = sorted(f[:-4] for f in os.listdir('.') if f.startswith(a + '.') and f.endswith(f'.{t}in'))
        assert len(vols) > 2, vols
        alias(A + 'both', TITLE='two databases', DBLIST=f'{a} {b}')
        alias(A + 'twice', DBLIST=f'{a} {b} {a}')
        alias(A + 'gi', TITLE='by GI', DBLIST=f'{a} {b}', GILIST=t + '.gil')
        alias(A + 'gib', DBLIST=a, GILIST=t + 'b.gil')
        alias(A + 'ti', DBLIST=f'{a} {b}', TILIST=t + '.til')
        alias(A + 'si', DBLIST=f'{a} {b}', SEQIDLIST=t + ('.sil' if v == '4' else '5.bsl'))
        alias(A + 'sivol', DBLIST=f'{vols[0]} {vols[2]}', SEQIDLIST=t + ('2.sil' if v == '4' else '25.bsl'))
        alias(A + 'tax', DBLIST=f'{a} {b}', TAXIDLIST=t + '.txl')
        alias(A + 'vols', TITLE='some volumes', DBLIST=f'{vols[1]} {vols[2]}')
        alias(A + 'range', DBLIST=a, FIRST_OID=20, LAST_OID=111)
        alias(A + 'rangeb', DBLIST=f'{A}range {b}')
        alias(A + 'num', TITLE='numbers', DBLIST=a, NSEQ=77, LENGTH=123456789012, STATS_NSEQ=1000, STATS_TOTLEN=99999999999, MIN_SEQ_LENGTH=6, MAX_SEQ_LENGTH=9999)
        alias(A + 'ginum', DBLIST=a, GILIST=t + '.gil', NSEQ=5, LENGTH=600)
        alias(A + 'nest', DBLIST=f'{A}gi {A}range {b}', TITLE='nested')
        alias(A + 'nest2', DBLIST=f'{A}both', GILIST=t + '2.gil')
        alias(A + 'loop', DBLIST=f'{A}loop2')
        alias(A + 'loop2', DBLIST=f'{A}loop')
        alias(A + 'missing', DBLIST=f'{a} nosuchdb')
        alias(A + 'empty', TITLE='x')
        alias(A + 'twogil', DBLIST=a, GILIST='a b')
        oidmask(f'{A}o.msk', 40, lambda i: i % 3 == 0 or i in (31, 32))
        alias(A + 'oid', DBLIST=vols[0], OIDLIST=f'{A}o.msk', NSEQ=15, LENGTH=5000)
        alias(A + 'oidtype', DBLIST=vols[0], OIDLIST=f'{A}o.msk', OID_MASK_TYPE=1)
        alias(A + 'memb', DBLIST=b, MEMB_BIT=1)
    alias(t + 'mixed', DBLIST=f'{t}a4 {t}b5')
    os.makedirs('group', exist_ok=True)
    write('group/index.alx', (open('group/index.alx').read() if t == 'n' else '') +
          f'ALIAS_FILE g1{ext}\nTITLE in a group\nDBLIST ../{t}a5\nGILIST ../{t}.gil\n\n  ALIAS_FILE\tg2{ext}\n#x\nTITLE  second\tone \nDBLIST g1 ../{t}b5\n')
for f in os.listdir('.'):
    if '.mask' in f: os.remove(f)

# Word counts for the window masker, in all formats; the last is found by its taxonomy id
os.makedirs('9606', exist_ok=True)
for name, options in (('wm.ascii', []), ('wm.binary', ['-unit', '11']), ('wm.oascii', []), ('wm.obinary', []), ('9606/wmasker.obinary', ['-unit', '10'])):
    run('windowmasker', '-mk_counts', '-in', 'na.fa', '-out', name, '-sformat', name.split('.')[1], *options)

# Profiles made by PSI-BLAST from relatives of some sequences: databases for rpsblast (in three volumes) and deltablast
bases = [x.split('\n')[1].replace('U', 'X').replace('O', 'X') for x in open('pa.fa').read().split('>')[1:]]
bases = [s[:400] for s in bases if len(s) > 60 and s.count('X') < 20][:60]
aa = 'ACDEFGHIKLMNPQRSTVWY'
with open('rps.fa', 'w') as f, open('rpsfam.fa', 'w') as g:
    for i, s in enumerate(bases):
        f.write(f'>lcl|rps{i} profile {i}\n{s}\n')
        for j in range(12):
            t = ''.join(c if r.random() < .55 + j * .03 else r.choice(['', aa[r.randrange(20)], aa[r.randrange(20)], aa[r.randrange(20)] * 2]) for c in s)
            g.write(f'>lcl|fam{i}_{j}\n{t}\n')
run('makeblastdb', '-in', 'rpsfam.fa', '-dbtype', 'prot', '-out', 'rpsfam')
os.makedirs('smp', exist_ok=True)
for i, s in enumerate(bases):
    write('smp/q.fa', f'>lcl|rps{i} profile {i}\n{s}\n')
    run('psiblast', '-query', 'smp/q.fa', '-db', 'rpsfam', '-parse_deflines', '-num_iterations', '2', '-out_pssm', f'smp/{i}.smp', '-out_ascii_pssm', 'smp/ascii', '-save_pssm_after_last_round', '-out', 'smp/out')
    # numbers of observations, which psiblast doesn't write but deltablast needs
    text = open(f'smp/{i}.smp').read()
    at = text.index('intermediateData {') + len('intermediateData {')
    depth = 1
    while depth:
        depth += {'{': 1, '}': -1}.get(text[at], 0)
        at += 1
    at = len(text[:at - 1].rstrip())
    write(f'smp/{i}.smp', text[:at] + ', numIndeptObsr { ' + ', '.join('{ %d, 10, -1 }' % r.randrange(20, 90) for _ in s) + ' }' + text[at:])
write('smp/all.pn', ''.join(f'smp/{i}.smp\n' for i in range(len(bases))))
run('makeprofiledb', '-in', 'smp/all.pn', '-out', 'rps', '-title', 'profiles', '-max_smp_vol', '20')
run('makeprofiledb', '-in', 'smp/all.pn', '-out', 'rps1', '-title', 'one volume')
run('makeprofiledb', '-in', 'smp/all.pn', '-out', 'delta', '-title', 'domains', '-dbtype', 'delta', '-obsr_threshold', '1')
