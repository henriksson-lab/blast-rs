"""Decides which functions count as ported. Nothing is taken on trust:

  signature  the Rust signature equals the one derived from the C declaration
  place      right file, same order as in C
  calls      the same project functions are called or referenced
  numbers    the same numeric literals appear (0, 1 and 2 excepted)
  complete   no todo!/unimplemented!/unreachable!, and every callee is ported
  rewritten  a function that isn't extern "C" is safe Rust now: its arguments may have other types,
             and those left out are in port/rewritten.txt, with the functions that Rust types replace
  compared   a test in tests/diff_*.rs calls it and the C original directly, or
             port/compared.txt lists it: tools/trace_all.sh ran the tests with every
             call traced, and arguments and results were the same bits on both sides.
             The list holds a hash of each Rust function; once that changes, the entry is void

Accepted differences need a written reason in port/exceptions.txt.
"""
import collections, csv, glob, hashlib, os, pickle, re, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_types as g
from concurrent.futures import ThreadPoolExecutor
from cmodel import load, CACHE, CFLAGS, ROOT, ident, rel, text, translation_units

if '--no-test' not in sys.argv and '--record' not in sys.argv:
    r = subprocess.run(['cargo', 'test', '-p', 'blast-rs', '--release', '--features', 'internals', '-q'], cwd=ROOT, capture_output=True, text=True)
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
gone, left, more = {}, collections.defaultdict(set), collections.defaultdict(set)      # functions that are safe Rust now
for l in open(f'{ROOT}/port/rewritten.txt'):
    if l.strip() and not l.startswith('#'):
        fn, what, why = [x.strip() for x in l.split('|')]
        assert why, l
        if what == 'gone':
            gone[fn] = why
        else:
            (left if what[0] == '-' else more)[fn].add(what[1:])
gone = {k: v for k, v in gone.items() if k in {r['c_name'] for r in rows.values()}}
for k in [k for k, r in rows.items() if r['c_name'] in gone]:
    del rows[k]
tests = '\n'.join(open(f).read() for f in glob.glob(f'{ROOT}/tests/diff_*.rs') + [f'{ROOT}/tests/common/blocks.rs'])  # which has both sides of a structure


def strip(s):
    """Blank out comments and strings, but keep the "C" of extern "C"."""
    return re.sub(r'/\*.*?\*/|//[^\n]*|"(?:[^"\\\n]|\\.)*"|\'(?:[^\'\\\n]|\\.)\'', lambda k: k.group() if k.group() == '"C"' else ' ', s, flags=re.S)


def expand(s):
    """Write out the macros that make whole functions (DEFINE_*, as in C)."""
    defs = {}
    for k in reversed(list(re.finditer(r'^macro_rules! (DEFINE_\w+) \{\s*\(([^)]*)\) => \{(.*?)\n    \};\n\}\n', s, re.M | re.S))):
        defs[k.group(1)] = (re.findall(r'\$(\w+):', k.group(2)), re.sub(r'(?m)^        ', '', k.group(3)))
        s = s[:k.start()] + s[k.end():]
    while (k := re.search(r'^(DEFINE_\w+)!\(([^;]*)\);', s, re.M)):
        ps, b = defs[k.group(1)]
        args = [x.strip() for x in k.group(2).split(',')]
        assert len(args) == len(ps), k.group()
        s = s[:k.start()] + re.sub(r'\$(\w+)', lambda x: args[ps.index(x.group(1))], b) + s[k.end():]
    return s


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


MACROS = {}
c_macros = {(md, n) for _, md, n, _, _, _ in e.macro_defs}
raw = 0
bad, ok, seen, files = [], set(), {}, collections.defaultdict(list)
for f in sorted({f"{ROOT}/{r['rust_file']}" for r in rows.values()} | set(glob.glob(f'{ROOT}/src/algo/blast/co*/*.rs'))):
    s = strip(expand(open(f, encoding='utf-8').read().replace('extern "C-unwind"', 'extern "C"')))     # C code that can be unwound
    raw += len(re.findall(r'(?m)^pub (?:unsafe )?extern "C" fn ', s)) if not f.endswith('/c_compat.rs') else 0
    rf = os.path.relpath(f, ROOT)
    for k in re.finditer(r'\bfn (\w+)\s*(?:<[^(]*>)?\s*\(', s):
        n = k.group(1)
        r = next((r for r in rows.values() if r['rust_name'] == n and r['rust_file'] == rf), None)
        if r:
            seen[r['c_name'] + '@' + rf] = (s, k.start(), rf)
            raw += not re.search(r'(?m)^pub (?:unsafe )?extern "C" $', s[:k.start()])
            files[rf].append(n)
        elif n in exc:
            raw -= bool(re.search(r'(?m)^pub (?:unsafe )?extern "C" $', s[:k.start()]))      # accepted by name, with a reason
        elif rf != 'src/c_compat.rs' and n not in exc and (tuple(rf.removeprefix('ncbi-toolkit/')[4:-3].split('/')), n) not in c_macros and max(s.rfind(x, 0, k.start()) for x in ('impl ', 'impl<', 'trait ')) <= s.rfind('\n}\n', 0, k.start()):
            bad.append((rf + ':' + n, 'has no C counterpart'))
if raw != len(seen) and not bad:
    sys.exit(f'checker lost track: {raw} functions in src/, {len(seen)} matched to C')


def digest(key):
    s_, p_, _ = seen[key]
    return hashlib.sha256(re.sub(r'\s+', ' ', s_[p_:s_.index('{', p_)] + body(s_, p_)).encode()).hexdigest()[:16]


if '--record' in sys.argv:                          # names of traced functions on standard input
    traced = set(sys.stdin.read().split())
    keys = sorted(k for k in seen if rows[k]['c_name'] in traced)
    with open(f'{ROOT}/port/compared.txt', 'w') as out:
        out.write('# Functions whose calls were identical in traced tests, and a hash of the Rust code. Written by tools/trace_all.sh.\n')
        out.writelines(f'{k} {digest(k)}\n' for k in keys)
    print(f'{len(keys)} functions recorded')
    sys.exit()
record = dict(l.split() for l in open(f'{ROOT}/port/compared.txt') if not l.startswith('#')) if os.path.exists(f'{ROOT}/port/compared.txt') else {}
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
    mod = tuple(rf.removeprefix('ncbi-toolkit/')[4:-3].split('/'))
    fn = m.functions[(mod, cn)]
    why = []
    sig = re.sub(r'\s+', ' ', re.sub(r'\bmut (?=\w+:)', '', s[p:s.index('{', p)])).strip()
    sig = sig.replace('( ', '(').replace(', )', ')').replace(',)', ')').replace(' )', ')')
    sig = re.sub(r'Option<CText>', '*mut c_char', re.sub(r'Option<TextRef>|\bTextRef\b', '*const c_char', sig))
    sig = re.sub(r"<'\w+>|'\w+ ", '', sig)
    sig = re.sub(r'(?:Option<)?\bGenCodeString\b>?', '*const u8', sig)
    sig = re.sub(r'(&(?:mut )?)Arc<(\w+)>', r'\1\2', sig)                                                                         # a shared structure
    sig = re.sub(r'Option<Box<(\w+)>>|Box<(\w+)>', lambda k: '*mut ' + (k[1] or k[2]), sig)                                  # what is passed like a pointer
    sig = re.sub(r'Option<&mut ((?:\*mut )?\w+)>|&mut ((?:\*mut )?\w+)', lambda k: '*mut ' + (k[1] or k[2]), sig)
    sig = re.sub(r'Option<&(\w+)>|&(\w+)', lambda k: '*ref ' + (k[1] or k[2]), sig)
    ret = fn['type'].split('(')[0].strip()
    ps = ', '.join(f'{ident(a) if a else "_"}: {e.rs(g.parse_type(t), mod)}' for a, t in fn['params'])
    rt = '' if ret == 'void' else ' -> ' + e.rs(g.parse_type(ret), mod)
    want = f'fn {n}({ps}){rt}'.replace('extern "C-unwind"', 'extern "C"')
    have = re.escape(re.sub(r'(?<=[(, ])_(?=\w)', '', sig)).replace(re.escape('*ref '), r'\*(?:const|mut)\ ').replace(re.escape('*const u8'), r'\*(?:const|mut)\ u8')  # also where C forgot const
    if not re.fullmatch(have, re.sub(r'(?<=[(, ])_(?=\w)', '', want)):        # _x: unused parameter
        why.append(('signature', f'{sig}  expected  {want}'))
    if re.search(r'(?m)^pub (?:unsafe )?$', s[:p]):     # rewritten: tools/trace.py matches the arguments
        why = [('signature', 'number of parameters')] if len([a for a, _ in fn['params'] if a not in left[cn]]) + len(more[cn]) != len(re.findall(r'\w+: ', re.sub(r'^fn \w+<.*?>\(', '(', sig))) else []
    elif not re.search(r'pub (?:unsafe )?extern "C" $', s[:p]):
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
    want_calls = {rows[k]['rust_name']: x for x in set(r['calls'].split() + r['takes_address_of'].split()) - set(gone)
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
    if record.get(key) != digest(key) and not re.search(rf'__{cn}\b|\bk!\(\w+, {n}\(', tests) and not (cn.startswith('_BlastSeqSrcImpl_') and re.search(rf'(?m)\b{n}\b', tests)):
        why.append(('compared', 'changed since the traced comparison' if key in record else 'no test compares it'))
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
        for x in set(r['calls'].split() + r['takes_address_of'].split()) - set(gone):
            if not any(k.startswith(x + '@') for k in ok) and not any(rows[k]['recursion_group'] and k.startswith(x + '@') and k in seen for k in rows):
                bad.append((r['c_name'], f'complete: callee {x} is not ported'))
                ok.discard(key)
                change = True
                break
for rf, ns in files.items():
    off = [next((k['c_file'].startswith('src'), int(k['c_line'])) for k in rows.values() if k['rust_file'] == rf and k['rust_name'] == n) for n in ns]
    if off != sorted(off):
        bad.append((rf, 'place: functions are not in C order'))
print(f'{len(ok)} of {len(rows)} functions ported and compared, {len(gone)} replaced by types, {sum(int(rows[k]["loc"]) for k in ok)} of {sum(int(r["loc"]) for r in rows.values())} lines')
for a, b in sorted(bad):
    print('  NOT DONE', a, '-', b)
sys.exit(bool(bad))
