"""Builds target/trace: a copy of the port, the original C and the tests in which every
function reports its calls. For each call both sides give the scalar arguments, then the
return value and the scalar fields of everything the pointer arguments point to.
tests/common/trace.rs compares the two streams, so one search checks every function it
reaches, call by call. Neither original is touched; only the copies are.
"""
import csv, os, pickle, re, shutil, subprocess, glob
from cmodel import CXX, ROOT, CACHE

OUT = f'{ROOT}/target/trace'
CCXX = f'{OUT}/reference/src/ncbi-blast-2.17.0+-src/c++'
SCALAR = {'u8', 'i8', 'u16', 'i16', 'u32', 'i32', 'u64', 'i64', 'usize', 'isize', 'f64', 'f32', 'c_char', 'c_int', 'c_long', 'Boolean', 'bool'}


def sh(*a):
    subprocess.run(a, check=True)


def split(s):
    s = s.replace('->', '=>').replace('=>', '\0')        # its `>` closes nothing
    r, d, cur = [], 0, ''
    for c in s:
        d += (c in '(<[') - (c in ')>]')
        if c == ',' and not d:
            r.append(cur); cur = ''
        else:
            cur += c
    return [x.strip().replace('\0', '->') for x in r + [cur] if x.strip()]


src = {f: open(f, encoding='utf-8').read() for d in ('src', 'ncbi-toolkit/src') for f in glob.glob(f'{ROOT}/{d}/**/*.rs', recursive=True)}
alias = {}
structs = {}
for f, s in src.items():
    if not re.search('/util/tables/|/algo/blast/(core|composition_adjustment)/', f):     # the C code
        continue
    mod = ('ncbi_toolkit::' if '/ncbi-toolkit/' in f else 'crate::') + f.rpartition('/src/')[2][:-3].replace('/', '::').removesuffix('::mod')
    for n, t in re.findall(r'(?m)^pub type (\w+) = (\w+);', s):
        alias[n] = t
    for k in re.finditer(r'(?ms)^pub (struct|union) (\w+)(?:<\'a>)? \{\n(.*?)^\}', s):
        if k.group(1) == 'struct' and '#[repr(C)]' in s[s.rfind('\n\n', 0, k.start()):k.start()]:
            structs[k.group(2)] = (mod, [(a, t.strip()) for a, t in re.findall(r'(?m)^    pub (\w+): (.*),$', k.group(3))])


structs['Blast_ScoreFreq'][1][:] = [x for x in structs['Blast_ScoreFreq'][1] if x[0] not in ('score_min', 'score_max')]  # C does not always set these
structs['GapEditScript'][1].append(('size()', 'i32'))  # its fields are private


def base(t):
    while t in alias and t not in SCALAR:
        t = alias[t]
    return t


def bits(e, t):
    t = base(t)
    return f'{e}.to_bits() as u64' if t in ('f64', 'f32') else f'{e} as i64 as u64'


TYPES = {n: i for i, n in enumerate(sorted(structs))}
PRIMS = {t: 1000 + i for i, t in enumerate(['i32', 'f64', 'i16', 'i64', 'u32', 'usize'])}
dump = ['#[allow(unused_variables, unused_unsafe)]', 'pub unsafe fn dump(ty: u32, p: *const c_void, o: &mut dyn FnMut(&str, u64)) {', '    unsafe { match ty {']
for n, i in TYPES.items():
    mod, fs = structs[n]
    dump.append(f'        {i} => {{ let p = p as *const {mod}::{n};')
    for a, t in fs:
        b = base(t)
        if b in SCALAR:
            dump.append(f'            o("{n}.{a}", {bits(f"(*p).{a}", t)});')
        elif t[0] in '*&' or t.startswith('Option<') or b.startswith('Option<'):
            dump.append(f'            o("{n}.{a}?", (*(&raw const (*p).{a} as *const usize) != 0) as u64);')
        elif b in structs:
            dump.append(f'            dump({TYPES[b]}, (&raw const (*p).{a}).cast(), o);')
        elif (k := re.match(r'\[(\w+); .*\]$', t)) and base(k.group(1)) in SCALAR:
            dump.append(f'            for x in 0..(*p).{a}.len() {{ o("{n}.{a}[]", {bits(f"(*p).{a}[x]", k.group(1))}) }}')
    dump.append('        }')
for t, i in PRIMS.items():
    dump.append(f'        {i} => o("*", {bits(f"(*(p as *const {t}))", t)}),')
dump += ['        _ => {} } }', '}']

rows = list(csv.DictReader(open(f'{ROOT}/port/manifest.csv')))
trees = {}
for f in glob.glob(f'{CACHE}/*.fns.pickle'):
    trees.update(pickle.load(open(f, 'rb')))
skip_dump = re.compile(r'Free|Clean|Realloc|Delete|Fini|[Dd]estr')
exclude = {}
for l in open(f'{ROOT}/port/trace_exceptions.txt'):
    p = [x.strip() for x in l.split('|')]
    if len(p) == 3:
        exclude.setdefault(p[0], set()).add(p[1])

rewritten = {}                                       # what differs from C besides the types
for l in open(f'{ROOT}/port/rewritten.txt'):
    p = [x.strip() for x in l.split('|')]
    if len(p) == 3:
        rewritten.setdefault(p[0], set()).add(p[1])

rs, cs, names, untraced = {}, {}, [], []
for i, r in enumerate(rows):
    names.append(r['c_name'])
    f = f"{ROOT}/{r['rust_file']}"
    n = trees[(r['c_file'], r['c_name'])]
    body = next(c for c in n['inner'] if c['kind'] == 'CompoundStmt')
    k = re.search(r'(?ms)^pub (?:unsafe )?(?:extern "C(?:-unwind)?" )?fn ' + r['rust_name'] + r'(?:<[^(]*?>)?\(((?:[^()]|\([^()]*\))*)\)(?: -> ([^{]*?))? \{\n', src[f])
    if n['loc'][2] or body['b'][2] or not k or 'gone' in rewritten.get(r['c_name'], ()) or 'function' in exclude.get(r['c_name'], ()):
        untraced.append(r['c_name'])
        continue
    ps = [re.match(r'(?:mut )?(\w+): (.*)', p, re.S).groups() for p in split(k.group(1))]
    ps = [(a, re.sub(r"<'\w+>", '', re.sub(r'\s+', ' ', t))) for a, t in ps]
    cps = [c.get('name') for c in n['inner'] if c['kind'] == 'ParmVarDecl']
    void = {c.get('name') for c in n['inner'] if c['kind'] == 'ParmVarDecl' and re.fullmatch(r'(const )?void \*', c['type']['qualType'])}
    left = rewritten.get(r['c_name'], set())
    more = {x[1:] for x in left if x[0] == '+'}
    left = {x for x in left if x[0] == '-'}
    assert more <= {a for a, _ in ps}, (r['c_name'], more)
    ps = [(a, t) for a, t in ps if a not in more]
    assert left <= {f'-{c}' for c in cps}, (r['c_name'], left, cps)
    kept = [c for c in cps if f'-{c}' not in left]
    assert len(ps) == len(kept), r['c_name']
    ret = (k.group(2) or '').strip()
    rv, cv, rp, cp, pre = [], [], [], [], []

    def add(a, c, t, dst_r, dst_c):
        if base(t) in SCALAR:
            dst_r.append(bits(a, t)); dst_c.append(f'TB({c})')
        elif t.startswith('&') or t.startswith('Box<') or t == 'TextRef':
            dst_r.append('1'); dst_c.append(f'({c}) != 0')
        elif t.startswith('*'):
            dst_r.append(f'!{a}.is_null() as u64'); dst_c.append(f'({c}) != 0')
        elif t.startswith('Option<') or base(t).startswith('Option<'):
            dst_r.append(f'{a}.is_some() as u64'); dst_c.append(f'({c}) != 0')

    dead = bool(skip_dump.search(r['c_name']))

    def ref(a, t):
        """For a reference: its address, taken before the call, and the type of pointer it would be in C"""
        if m := re.match(r'&(?:mut )?Arc<(\w+)>$', t):
            pre.append(f'let trace_{a}: *const std::sync::Arc<_> = core::ptr::from_ref(&*{a});')        # the structure may be another one afterwards
            return f'std::sync::Arc::as_ptr(&*trace_{a})', f'*mut {m.group(1)}'
        m = re.match(r'(Option<)?&(?:\'\w+ )?(mut )?(?:\[(\w+)(?:; [^]]*)?\]|(\w+))>?$', t)
        if not m or m.group(4) == 'CStr':
            return a, t
        const = f'{a}.as_ptr() as' if m.group(3) else f'core::ptr::from_ref({a}) as' if not m.group(2) else f'core::ptr::from_ref(&*{a}) as'
        if m.group(1):
            const = f'{a}.as_ref().map_or(core::ptr::null(), |p| {"p.as_ptr()" if m.group(3) else "core::ptr::from_ref(&**p)"}) as'
        pre.append(f'let trace_{a} = {const} *const core::ffi::c_void;')
        return f'trace_{a}', f'*{"mut" if m.group(2) else "const"} {m.group(3) or m.group(4)}'

    def ptr(a, c, t):
        a0, (a, t) = a, ref(a, t) if a != 'trace_r' else (a, t)
        m = re.match(r'\*(?:mut|const) (\w+)$', t)
        if not m or dead or a0 in exclude.get(r['c_name'], ()):
            return
        b = base(m.group(1))
        ty = TYPES.get(b, PRIMS.get(b) if t.startswith('*mut') else None)
        if ty is not None:
            rp.append(f'({ty}, {a} as *const c_void)'); cp.append((ty, c))

    for (a, t), c in zip(ps, kept):
        if c and not (c in void and not t.startswith('*')):          # `void*` may point to a pointer, where the port has a reference
            if a + '?' not in exclude.get(r['c_name'], ()):          # `name?`: not even whether it is null
                add(a, c, t, rv, cv)
            ptr(a, c, t)
    rr, cr = [], []
    if ret and ret != '!':
        if 'return' not in exclude.get(r['c_name'], ()):
            add('trace_r', 'trace_r', ret, rr, cr)
            if m := re.match(r'Box<(\w+)>$', ret):
                ptr('core::ptr::from_ref(&*trace_r)', 'trace_r', f'*mut {m.group(1)}')
            elif m := re.match(r'Option<Box<(\w+)>>$', ret):
                ptr('trace_r.as_deref().map_or(core::ptr::null(), |p| core::ptr::from_ref(p))', 'trace_r', f'*mut {m.group(1)}')
            else:
                ptr('trace_r', 'trace_r', ret)
    # Rust: the body becomes a closure; what it returns a reference into has to be moved into it
    own = ' '.join(f'let {a} = {a};' for a, t in ps if '&mut ' in t or "&'a mut " in t) if '&mut ' in ret or "'a" in ret else ''
    e = src[f].index('\n}\n', k.end() - 1)
    rs.setdefault(f, []).append((k.end(), f'    {" ".join(pre)}\n    unsafe {{ crate::trace::event(1, {i}, 0, &[{", ".join(rv)}], &[]) }};\n    let trace_r{": " + ret if ret else ""} = (move || {("-> " + ret) if ret else ""} {{ {own}\n'))
    rs[f].append((e + 1, f'    }})();\n    unsafe {{ crate::trace::event(1, {i}, 1, &[{", ".join(rr)}], &[{", ".join(rp)}]) }};\n    trace_r\n'))
    # C: the body becomes a function of its own
    a, b, z = n['b'][0][1], body['b'][0][1], body['e'][0][1] + 1
    cs.setdefault(r['c_file'], []).append((a, b, z, i, r['c_name'], [c for c in cps], n['type']['qualType'].split('(')[0].strip() != 'void', cv, cr, cp))

for d in ('src', 'ncbi-toolkit', 'tests', 'oracle', 'port'):
    shutil.rmtree(f'{OUT}/{d}', ignore_errors=True)
    shutil.copytree(f'{ROOT}/{d}', f'{OUT}/{d}')
if not os.path.exists(CCXX):
    for d in ('include', 'src/algo/blast', 'src/util/tables'):
        os.makedirs(os.path.dirname(f'{CCXX}/{d}'), exist_ok=True)
        sh('cp', '-cR', f'{CXX}/{d}', f'{CCXX}/{d}')
s = open(f'{ROOT}/Cargo.toml').read()
open(f'{OUT}/Cargo.toml', 'w').write(re.sub(r'\[\[(?:bench|example)\]\].*?\n(?=\n|\[|\Z)', '', s, flags=re.S).replace(', "oracle_cxx"', ''))

for f, ed in rs.items():
    s = src[f]
    for at, t in sorted(ed, reverse=True):
        s = s[:at] + t + s[at:]
    if 'use core::ffi::c_void' not in s and not re.search(r'use (core|std)::ffi::\{[^}]*\bc_void\b', s):
        s = s.replace('as *const c_void)', 'as *const core::ffi::c_void)')
    if f.endswith('/core/pattern.rs'):                 # unset locals are 0 in C too, see build.rs below
        old = '.unwrap_or_else(|| vec![0; PHI_MAX_HIT as usize])'
        assert s.count(old) == 1
        s = s.replace(old, '.map_or_else(|| vec![0; PHI_MAX_HIT as usize], |mut hits| { hits.fill(0); hits })')
    open(f.replace(ROOT, OUT, 1), 'w').write(s)

for r in rows:                                       # without any, it has to be as the original again
    cs.setdefault(r['c_file'], [])
for f, fs in cs.items():
    s = open(f'{CXX}/{f}', 'rb').read()
    for a, b, z, i, n, ps, ret, cv, cr, cp in sorted(fs, reverse=True):
        head = s[a:b].decode('latin-1')
        plain = re.sub(r'/\*.*?\*/|//[^\n]*', ' ', head, flags=re.S)
        assert len(re.findall(rf'\b{n}\b\s*\(', plain)) == 1, (n, plain)
        inner = re.sub(rf'\b{n}\b(?=\s*\()', n + '__b', plain, count=1)
        call = f'{n}__b({", ".join(p or "0" for p in ps)})'
        arr = lambda x: f'(trace_u64[]){{{", ".join(x) or "0"}}}, {len(x)}'
        w = f'{plain}{{ trace_event({i}, 0, {arr(cv)}, 0, 0, 0); '
        w += f'__typeof__({call}) trace_r = {call}; ' if ret else f'{call}; '
        w += f'trace_event({i}, 1, {arr(cr)}, (const unsigned[]){{{", ".join(str(t) for t, _ in cp) or "0"}}}, (const void*[]){{{", ".join("(const void*)" + c for _, c in cp) or "0"}}}, {len(cp)}); '
        w += ('return trace_r; ' if ret else '') + '}\n'
        s = s[:a] + (plain.rstrip() + ';\n' + inner).encode('latin-1') + s[b:z] + b'\n' + w.encode('latin-1') + s[z:]
    p = f'{CCXX}/{f}'
    if not os.path.exists(p) or open(p, 'rb').read() != s:
        open(p, 'wb').write(s)

s = open(f'{OUT}/oracle/build.rs').read()             # unset locals are 0, as in the port
open(f'{OUT}/oracle/build.rs', 'w').write(s.replace('b.flag("-ffp-contract=off")', 'b.flag("-ftrivial-auto-var-init=zero").flag("-ffp-contract=off")'))
H = '''#include <stdlib.h>
#include <string.h>
typedef unsigned long long trace_u64;
extern void trace_event(unsigned id, int phase, const trace_u64* v, int n, const unsigned* t, const void* const* p, int np);
static inline trace_u64 trace_d(double x) { trace_u64 r; memcpy(&r, &x, 8); return r; }
static inline trace_u64 trace_f(float x) { unsigned r; memcpy(&r, &x, 4); return r; }
#define TB(x) __builtin_choose_expr(__builtin_types_compatible_p(__typeof__(x), double), trace_d((double)(x)), \\
    __builtin_choose_expr(__builtin_types_compatible_p(__typeof__(x), float), trace_f((float)(x)), (trace_u64)(long long)(x)))
#define malloc(n) calloc(1, (n))
'''
open(f'{OUT}/oracle/trace.h', 'w').write(H)
for f in glob.glob(f'{OUT}/oracle/generated/*.c'):
    s = open(f).read()
    open(f, 'w').write('#include "trace.h"\n' + s)
RUNTIME = open(f'{ROOT}/tests/common/trace_runtime.rs').read()
open(f'{OUT}/src/trace.rs', 'w').write(RUNTIME + '\n' + '\n'.join(dump) + f'\n\npub static NAMES: [&str; {len(names)}] = [' + ', '.join(f'"{n}"' for n in names) + '];\n')
s = open(f'{OUT}/src/lib.rs').read()
open(f'{OUT}/src/lib.rs', 'w').write(s + '\npub mod trace;\n')
# The toolkit comes before the crate with the runtime, so its calls are linked to it.
sig = '(side: usize, id: u32, phase: u32, v: &[u64], p: &[(u32, *const core::ffi::c_void)])'
s = open(f'{OUT}/src/trace.rs').read()
open(f'{OUT}/src/trace.rs', 'w').write(s + f'\n#[unsafe(no_mangle)]\npub unsafe fn rust_trace_event{sig} {{ unsafe {{ event(side, id, phase, v, p) }} }}\n')
open(f'{OUT}/ncbi-toolkit/src/trace.rs', 'w').write(f'unsafe extern "Rust" {{ fn rust_trace_event{sig}; }}\npub unsafe fn event{sig} {{ unsafe {{ rust_trace_event(side, id, phase, v, p) }} }}\n')
s = open(f'{OUT}/ncbi-toolkit/src/lib.rs').read()
open(f'{OUT}/ncbi-toolkit/src/lib.rs', 'w').write(s + '\npub mod trace;\n')
print(len(names) - len(untraced), 'functions traced; not:', ' '.join(untraced)[:3000])
