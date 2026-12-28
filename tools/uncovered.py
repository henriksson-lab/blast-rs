"""After tools/coverage.sh: C functions with lines no test runs, most first; with a name, those lines."""
import collections, csv, os, re, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
hits = collections.defaultdict(dict)
f = None
for l in open(f'{R}/target/coverage/lcov.info'):
    if l.startswith('SF:'):
        f = l[3:].strip().split('/c++/')[-1]
    elif l.startswith('DA:'):
        n, c = l[3:].split(',')[:2]
        hits[f][int(n)] = max(hits[f].get(int(n), 0), int(c))
starts = collections.defaultdict(list)
for r in csv.DictReader(open(f'{R}/port/manifest.csv')):
    starts[r['c_file']].append((int(r['c_line']), r['c_name']))
rows = []
for f, st in starts.items():
    if f not in hits:
        continue
    st.sort()
    src = open(next(p for p in [f'{R}/reference/src/ncbi-blast-2.17.0+-src/c++/{f}'] if os.path.exists(p)), errors='replace').read().split('\n')
    for i, (a, n) in enumerate(st):
        z = st[i + 1][0] if i + 1 < len(st) else 10 ** 9
        miss = [k for k, c in sorted(hits[f].items()) if a <= k < z and not c]
        # A block that only reports, frees or returns is an error exit.
        real, j = [], 0
        while j < len(miss):
            e = j
            while e + 1 < len(miss) and miss[e + 1] - miss[e] <= 2:
                e += 1
            code = [src[k - 1].strip() for k in miss[j:e + 1]]
            plain = [c for c in code if c and not re.match(r'(/\*|\*|//|[{}]+;?$|\}? ?else ?\{?$|break;|return\b|sfree|free\(|goto|\w*(Free|Delete)\w*\(|\w+ = \w*Free\w*\(|.*Blast_MessageWrite|.*Blast_Perror|"|status = )', c)]
            if plain:
                real += miss[j:e + 1]
            j = e + 1
        rows.append((len(real), len(miss), n, f, real, src))
rows.sort(key=lambda r: -r[0])
if len(sys.argv) > 1:
    for r in rows:
        if r[2] in sys.argv[1:]:
            print('==', r[2], r[3], r[0])
            last = 0
            for k in r[4]:
                if k > last + 2:
                    print('   ...')
                print(f'{k:5} {r[5][k - 1][:150]}')
                last = k
else:
    print(sum(r[1] for r in rows), 'lines never run,', sum(r[0] for r in rows), 'without plain error exits')
    for r in rows[:90]:
        print(f'{r[0]:4} {r[1]:4} {r[2]} ({r[3].split("/")[-1]})')
