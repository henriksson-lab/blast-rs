"""Decides which functions count as ported. Nothing is taken on trust:

  signature  the Rust signature equals the one derived from the C declaration
  place      right file, same order as in C
  calls      the same project functions are called or referenced
  numbers    the same numeric literals appear (0, 1 and 2 excepted)
  complete   no todo!/unimplemented!/unreachable!, and every callee is ported
  compared   a test in tests/diff_*.rs runs it against the C original

Accepted differences need a written reason in port/exceptions.txt.
"""
import collections, csv, glob, os, pickle, re, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_types as g
from concurrent.futures import ThreadPoolExecutor
from cmodel import load, CACHE, CFLAGS, ROOT, ident, rel, text, translation_units

if '--no-test' not in sys.argv:
    r = subprocess.run(['cargo', 'test', '--release', '-q'], cwd=ROOT, capture_output=True, text=True)
    if r.returncode:
        sys.exit('comparison tests fail, so nothing counts as ported:\n' + (r.stdout + r.stderr)[-3000:])
m = load()
e = g.Emitter(m)
rows = {r['c_name'] + '@' + r['rust_file']: r for r in csv.DictReader(open(f'{ROOT}/port/manifest.csv'))}
rust_names = {r['rust_name'] for r in rows.values()}
exc = collections.defaultdict(set)
for l in open(f'{ROOT}/port/exceptions.txt'):
    if l.strip() and not l.startswith('#'):
        fn, what, why = [x.strip() for x in l.split('|')]
        assert why, l
        exc[fn].add(what)
tests = '\n'.join(open(f).read() for f in glob.glob(f'{ROOT}/tests/diff_*.rs'))


def strip(s):
    """Blank out comments and strings, but keep the "C" of extern "C"."""
    return re.sub(r'/\*.*?\*/|//[^\n]*|"(?:[^"\\\n]|\\.)*"|\'(?:[^\'\\\n]|\\.)\'', lambda k: k.group() if k.group() == '"C"' else ' ', s, flags=re.S)


def body(s, p):
    a = s.index('{', p)
    d = 0
    for i in range(a, len(s)):
        d += {'{': 1, '}': -1}.get(s[i], 0)
        if not d:
            return s[a:i + 1]


def numbers(s, macros=()):
    out = set()
    s = re.sub(r"'(?:[^'\\]|\\.)'", ' ', s)
    for t in re.findall(r'(?<![\w.])(0[xX][0-9a-fA-F_]+|(?:\d[\d_]*\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)', s):
        t = t.replace('_', '')
        out.add(float(int(t, 16)) if t[:2].lower() == '0x' else float(t))
    return out - {0., 1., 2.}


MACROS = {'__sfree': 'sfree!'}
c_macros = {(md, n) for _, md, n, _, _, _ in e.macro_defs}
bad, ok, seen, files = [], set(), {}, collections.defaultdict(list)
for f in glob.glob(f'{ROOT}/src/**/*.rs', recursive=True):
    s = strip(open(f, encoding='utf-8').read())
    rf = os.path.relpath(f, ROOT)
    for k in re.finditer(r'\bfn (\w+)\s*(?:<[^(]*>)?\s*\(', s):
        n = k.group(1)
        r = next((r for r in rows.values() if r['rust_name'] == n and r['rust_file'] == rf), None)
        if r:
            seen[r['c_name'] + '@' + rf] = (s, k.start(), rf)
            files[rf].append(n)
        elif rf != 'src/c_compat.rs' and n not in exc and (tuple(rf[4:-3].split('/')), n) not in c_macros and s.rfind('impl ', 0, k.start()) <= s.rfind('\n}\n', 0, k.start()):
            bad.append((rf + ':' + n, 'has no C counterpart'))
raw = sum(len(re.findall(r'(?m)^pub unsafe extern "C" fn ', open(f, encoding='utf-8').read())) for f in glob.glob(f'{ROOT}/src/**/*.rs', recursive=True))
if raw != len(seen) and not bad:
    sys.exit(f'checker lost track: {raw} functions in src/, {len(seen)} matched to C')
active = collections.defaultdict(set)               # source lines that reach the compiler


def lines(tu):
    out = subprocess.run(['clang', *CFLAGS, '-E', tu], capture_output=True, text=True, errors='replace').stdout
    f, n, r = '', 0, collections.defaultdict(set)
    for l in out.splitlines():
        k = re.match(r'# (\d+) "(.*?)"', l)
        if k:
            n, f = int(k.group(1)), rel(k.group(2))
            continue
        if l.strip():
            r[f].add(n)
        n += 1
    return r


with ThreadPoolExecutor(5) as pool:
    for r in pool.map(lines, translation_units()):
        for f, v in r.items():
            active[f] |= v
c_body = {}
for f in glob.glob(f'{CACHE}/*.fns.pickle'):
    for k_, n_ in pickle.load(open(f, 'rb')).items():
        b_ = next(c for c in n_['inner'] if c['kind'] == 'CompoundStmt')
        c_body[k_] = (b_['b'][0][1], b_['e'][0][1] + 1, b_['b'][2])
for key, (s, p, rf) in seen.items():
    r = rows[key]
    n, cn = r['rust_name'], r['c_name']
    mod = tuple(rf[4:-3].split('/'))
    fn = m.functions[(mod, cn)]
    why = []
    sig = re.sub(r'\s+', ' ', re.sub(r'\bmut (?=\w+:)', '', s[p:s.index('{', p)])).strip()
    sig = sig.replace('( ', '(').replace(', )', ')').replace(',)', ')').replace(' )', ')')
    ret = fn['type'].split('(')[0].strip()
    ps = ', '.join(f'{ident(a) if a else "_"}: {e.rs(g.parse_type(t), mod)}' for a, t in fn['params'])
    rt = '' if ret == 'void' else ' -> ' + e.rs(g.parse_type(ret), mod)
    want = f'fn {n}({ps}){rt}'
    if re.sub(r'(?<=[(, ])_(?=\w)', '', sig) != re.sub(r'(?<=[(, ])_(?=\w)', '', want):        # _x: unused parameter
        why.append(('signature', f'{sig}  expected  {want}'))
    if not re.search(r'pub unsafe extern "C" $', s[:p]):
        why.append(('signature', 'not pub unsafe extern "C"'))
    b = body(s, p)
    for q in set(re.findall(r'\b(\w+)!', b)):          # code reached through this file's macros
        k = re.search(rf'macro_rules! {q}\b', s)
        if k and q + '!' not in MACROS.values() and f'macro_rules! {q} ' not in b:
            b += body(s, k.start())
    ct = text(fn['file'])
    blank = re.sub(r'/\*.*?\*/|//[^\n]*|"(?:[^"\\\n]|\\.)*"|\'(?:[^\'\\\n]|\\.)\'', lambda k: re.sub(r'[^\n]', ' ', k.group()), ct, flags=re.S)
    a, z, macro = c_body[(fn['file'], cn)]           # range known to clang
    c = None if macro else blank[a:z]
    want_calls = {rows[k]['rust_name']: x for x in set(r['calls'].split() + r['takes_address_of'].split())
                  for k in rows if k.startswith(x + '@')}
    for rn, x in want_calls.items():
        tok = MACROS.get(x, rn)
        if tok not in b if tok.endswith('!') else not re.search(rf'\b{rn}\b', b):
            why.append(('calls', f'{x} missing'))
    noassert = b
    while 'debug_assert!(' in noassert:             # C compiled with NDEBUG has no assertions
        q = noassert.index('debug_assert!(')
        d, i = 0, q + 13
        while True:
            d += {'(': 1, ')': -1}.get(noassert[i], 0)
            i += 1
            if not d:
                break
        noassert = noassert[:q] + noassert[i:]
    for x in set(re.findall(r'\b(\w+)\s*\(', noassert)) & rust_names - set(want_calls):
        why.append(('calls', f'{x} not called in C'))
    if c:
        live = ''.join(l for i, l in enumerate(c.splitlines(True), blank.count('\n', 0, a) + 1) if i in active[fn['file']])
        lost, extra = numbers(live) - numbers(b), numbers(b) - numbers(c)      # `live`: without disabled #if parts
        if lost or extra:
            why.append(('numbers', f'only in C {sorted(lost)}, only in Rust {sorted(extra)}'))
    if re.search(r'\b(todo|unimplemented|unreachable)!', b):
        why.append(('complete', 'placeholder macro'))
    if not re.search(rf'__{cn}\b', tests):
        why.append(('compared', 'no comparison test names it'))
    why = [w for w in why if w[0] not in exc[cn]]
    if why:
        bad += [(cn, f'{a}: {b_}') for a, b_ in why]
    else:
        ok.add(key)
change = True
while change:
    change = False
    for key in list(ok):
        r = rows[key]
        for x in r['calls'].split() + r['takes_address_of'].split():
            if not any(k.startswith(x + '@') for k in ok) and not any(rows[k]['recursion_group'] and k.startswith(x + '@') and k in seen for k in rows):
                bad.append((r['c_name'], f'complete: callee {x} is not ported'))
                ok.discard(key)
                change = True
                break
for rf, ns in files.items():
    off = [next((k['c_file'].startswith('src'), int(k['c_line'])) for k in rows.values() if k['rust_file'] == rf and k['rust_name'] == n) for n in ns]
    if off != sorted(off):
        bad.append((rf, 'place: functions are not in C order'))
print(f'{len(ok)} of {len(rows)} functions ported and compared, {sum(int(rows[k]["loc"]) for k in ok)} of {sum(int(r["loc"]) for r in rows.values())} lines')
for a, b in sorted(bad):
    print('  NOT DONE', a, '-', b)
sys.exit(bool(bad))
