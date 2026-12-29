"""Makes the databases of tests/proteinkmer.rs: families of proteins with GIs, in three volumes and an alias of them, and an odd one.
usage: make_kmer_databases.py <directory of NCBI's programs>, in the directory to write to"""
import os, random, subprocess, sys
r = random.Random(11)
AA = 'ACDEFGHIKLMNPQRSTVWY'
seq = lambda n: ''.join(r.choice(AA) for _ in range(n))
def mutate(s, p):
    return ''.join(('' if r.random() < .1 else seq(1) + (seq(3) if r.random() < .1 else '')) if r.random() < p else c for c in s)
families = [seq(r.randrange(60, 900)) for _ in range(40)]
repeat = seq(25)
n = 0
def record(s):
    global n
    n += 1
    k = r.random()
    ids = ['gi|%d|ref|NP_%06d.1|' % (1000 + n, n)] if k < .8 else ['ref|NP_%06d.1|' % n] if k < .9 else ['gi|%d|ref|NP_%06d.1|' % (1000 + n, n), 'gi|%d|gb|AAA%05d.1|' % (5000 + n, n)]
    return '>' + '\x01'.join('%s protein %d' % (i, n) for i in ids) + '\n' + s + '\n'
names = ['kmer_a', 'kmer_b', 'kmer_c']
for name, count in zip(names, (150, 90, 210)):
    with open(name + '.fa', 'w') as f:
        for i in range(count):
            k = r.random()
            s = mutate(r.choice(families), r.choice([0, .02, .05, .1, .3, .5]))
            if k < .05: s = seq(r.randrange(1, 12))
            elif k < .08: s = 'X' * r.randrange(3, 300)
            elif k < .12: s = s[:40] + 'X' * r.randrange(1, 40) + s[40:]
            elif k < .16: s = repeat * r.randrange(2, 30)
            elif k < .20: s = s[:50] + r.choice(['S', 'AG', 'PQP', 'KRKR']) * r.randrange(10, 80) + s[50:]
            elif k < .23: s = ''.join(r.choice(AA + 'BZUOJ*-') if r.random() < .05 else c for c in s).replace('-', 'X')
            elif k < .25: s = mutate(r.choice(families) + r.choice(families) + r.choice(families) + r.choice(families) + r.choice(families), .05)
            f.write(record(s or 'M'))
with open('kmer_x.fa', 'w') as f:
    for i in range(5): f.write(record('X' * (20 + i)))
for name in names + ['kmer_x']:
    subprocess.check_call([os.path.join(sys.argv[1], 'makeblastdb'), '-in', name + '.fa', '-dbtype', 'prot', '-parse_seqids', '-title', name, '-out', name], stdout=subprocess.DEVNULL)
subprocess.check_call([os.path.join(sys.argv[1], 'blastdb_aliastool'), '-dblist', ' '.join(names), '-dbtype', 'prot', '-title', 'all', '-out', 'kmer_all'], stdout=subprocess.DEVNULL)
