"""usage: bench.py WORK NCBI_BIN BLAST_RS [name ...]: the table of benchmarks in README.md.

Needs WORK/uniprot_sprot.fasta (Swiss-Prot, from uniprot.org) and WORK/chr1.fa, chr2.fa, chr3.fa (human, hg38, from UCSC). Makes the
databases (version 4) with NCBI's makeblastdb, and the queries from their sequences with a fixed seed: proteins as they are; mRNAs are
proteins with 15% of the residues changed, translated back, between two untranslated ends; contigs, genes and reads are pieces of the
chromosomes with 3%, 10% and 1% of the bases changed. Runs of the two alternate, on an otherwise idle computer; the median counts.
env: K runs of each (3), THREADS (8), MAGIC and MAGIC_RS: NCBI's magicblast and the blast-rs to compare it with."""
import hashlib, os, random, re, statistics, subprocess, sys
W, N, B = [os.path.abspath(x) for x in sys.argv[1:4]]; only = sys.argv[4:]
K = int(os.environ.get('K', 3)); T = os.environ.get('THREADS', '8')
MAGIC = os.environ.get('MAGIC', N + '/magicblast'); MAGIC_RS = os.environ.get('MAGIC_RS', B)
CASES = [  # name, what is searched for, where, arguments
    ('blastp', '100 proteins', 'Swiss-Prot', 'blastp -query proteins.fa -db sprot -outfmt 6'),
    ('blastx', '40 mRNAs', 'Swiss-Prot', 'blastx -query mrnas.fa -db sprot -outfmt 6'),
    ('psiblast, 3 iterations', '1 protein', 'Swiss-Prot', 'psiblast -query protein.fa -db sprot -num_iterations 3 -outfmt 6'),
    ('tblastn', '30 proteins', 'chr1-3', 'tblastn -query proteins30.fa -db chr123 -outfmt 6'),
    ('tblastx', '1 gene', 'chr1-3', 'tblastx -query gene.fa -db chr123 -outfmt 6'),
    ('blastn -task megablast', '10 contigs', 'chr1-3', 'blastn -task megablast -query contigs.fa -db chr123 -outfmt 6'),
    ('blastn -task blastn', '5 genes', 'chr1-3', 'blastn -task blastn -query genes.fa -db chr123 -outfmt 6'),
    ('magicblast', '200,000 reads', 'chr1-3', 'magicblast -query reads.fa -db chr123 -no_unaligned'),
]

def make():
    r = random.Random(5)
    p = [x.split('\n', 1)[1].replace('\n', '') for x in ('\n' + open(W + '/uniprot_sprot.fasta').read()).split('\n>')[1:]]
    p = [x for x in p if 60 <= len(x) <= 3000]
    g = ''.join(x.strip() for c in '123' for x in open(f'{W}/chr{c}.fa') if x[0] != '>').upper()
    codon = dict(zip('ACDEFGHIKLMNPQRSTVWY', 'GCC TGC GAC GAG TTC GGC CAC ATC AAG CTG ATG AAC CCC CAG CGG AGC ACC GTG TGG TAC'.split()))
    def piece(n):
        while True:
            i = r.randrange(len(g) - n)
            if 'N' not in g[i:i + n]: return g[i:i + n]
    def change(s, rate, letters='ACGT'): return ''.join(r.choice(letters) if r.random() < rate else c for c in s)
    def strand(s): return s if r.random() < .5 else s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
    def write(f, q): open(f'{W}/{f}', 'w').write(''.join(f'>q{i}\n{s}\n' for i, s in enumerate(q)))
    genomic = lambda n, a, b, rate: [strand(change(piece(r.randrange(a, b)), rate)) for _ in range(n)]
    write('proteins.fa', r.sample(p, 100)); write('proteins30.fa', r.sample(p, 30)); write('protein.fa', [next(x for x in p if 300 < len(x) < 400)])
    write('mrnas.fa', [strand(piece(150) + ''.join(codon.get(c, 'NNN') for c in change(x, .15, ''.join(codon))) + piece(300)) for x in r.sample(p, 40)])
    write('contigs.fa', genomic(10, 2000, 20000, .03)); write('genes.fa', genomic(5, 600, 2500, .1)); write('gene.fa', genomic(1, 1000, 1001, .1))
    write('reads.fa', genomic(200000, 150, 151, .01))
    for f, kind, out in (('uniprot_sprot.fasta', 'prot', 'sprot'), ('chr1.fa chr2.fa chr3.fa', 'nucl', 'chr123')):
        subprocess.run([N + '/makeblastdb', '-in', f, '-dbtype', kind, '-blastdb_version', '4', '-title', out, '-out', out], cwd=W, check=True, stdout=subprocess.DEVNULL)

def run(command):
    """seconds, seconds of CPU, GB of memory, hash of the lines that are not comments"""
    r = subprocess.run(['/usr/bin/time', '-l', *command, '-num_threads', T], cwd=W, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    e = r.stderr.decode(errors='replace')
    assert r.returncode == 0, (command, e[:500])
    real, user, system = map(float, re.search(r'([\d.]+) real\s+([\d.]+) user\s+([\d.]+) sys', e.replace(',', '.')).groups())
    lines = sorted(x for x in r.stdout.split(b'\n') if x[:1] not in (b'#', b'@'))      # the order of magicblast's depends on the threads
    return real, user + system, int(re.search(r'(\d+)\s+maximum resident', e)[1]) / 1e9, hashlib.md5(b'\n'.join(lines)).hexdigest()

if not os.path.exists(W + '/chr123.nsq'): make()
print('| Program | Query | Database | Time, s | CPU time, s | Peak memory, GB | Output |\n|---|---|---|---|---|---|---|', flush=True)
for name, query, db, args in CASES:
    if only and name.split(',')[0].split()[-1] not in only: continue
    program, *rest = args.split()
    ncbi = [MAGIC if program == 'magicblast' else f'{N}/{program}', *rest]
    ours = [MAGIC_RS if program == 'magicblast' else B, program, *rest]
    a, b = [], []
    for i in range(K):
        for to, command in ((a, ncbi), (b, ours))[::-1 if i % 2 else 1]: to.append(run(command))
    def cell(j, digits):
        x, y = (statistics.median(v[j] for v in s) for s in (b, a))
        return f'{x:.{digits}f} / {y:.{digits}f} = **{x / y:.2f}**'
    print(f'| {name} | {query} | {db} | {cell(0, 1)} | {cell(1, 1)} | {cell(2, 2)} | {"same" if len({v[3] for v in a + b}) == 1 else "differs"} |', flush=True)
