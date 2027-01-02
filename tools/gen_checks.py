"""Emits the C oracle wrappers and the Rust side of the layout/constant/table comparison.

The C compiler reports what the original source means, the Rust compiler reports
what the port means; this script only supplies the names to compare.
"""
import collections, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_types as g
from cmodel import load, ROOT, CXX, ident, module_of, translation_units

m = load()
e = g.Emitter(m)
e.run()
tus = {os.path.basename(p)[:-2]: os.path.relpath(p, CXX) for p in translation_units()}
C, R = collections.defaultdict(list), []
rust = lambda mod, n: ('blast_rs::' if mod[0] == 'algo' else 'ncbi_toolkit::') + '::'.join(mod) + '::' + n
count = collections.Counter()


def private(mod, name, field):
    f = f'{ROOT}/{"" if mod[0] == "algo" else "ncbi-toolkit/"}src/{"/".join(mod)}.rs'
    k = re.search(rf'(?ms)^pub struct {name} \{{\n(.*?)^\}}', open(f).read()) if os.path.exists(f) else None
    return bool(k and re.search(rf'(?m)^    {field}: ', k.group(1)))


def record(tu, mod, name, e_, cexpr):
    """cexpr: C lvalue of the record, from a null pointer."""
    path = rust(mod, name)
    if name not in shorter:
        C[tu].append(f'R("{name}", sizeof({cexpr}), 0, _Alignof(__typeof__({cexpr})))')
        R.append(f'    rec!(out, "{name}", {path});')
        count['records'] += 1
    for f in e_['fields']:
        if f['name'] in shorter.get(name, ()) or f['name'] in overlaid.get(name, ()):
            continue
        if 'bits' in f:
            C[tu].append(f'B("{name}", "{f["name"]}", __typeof__({cexpr}), {f["name"]})')
            R.append(f'    bits!(out, "{name}", "{f["name"]}", {path}, set_{ident(f["name"])}, {ident(f["name"])});')
            count['bitfields'] += 1
            continue
        if private(mod, name, f['name']):                     # the module has an assertion of its own for these
            continue
        C[tu].append(f'F("{name}", "{f["name"]}", {cexpr}, {f["name"]})')
        R.append(f'    fld!(out, "{name}", "{f["name"]}", {path}, {ident(f["name"])});')
        count['fields'] += 1
        if f.get('nested'):
            record(tu, mod, f'{name}_{f["name"]}', f['nested'], f'{cexpr}.{f["name"]}')


def same_layout(mod, name):
    """False for a type that is safe Rust now, whose layout is its own"""
    f = f'{ROOT}/{"" if mod[0] == "algo" else "ncbi-toolkit/"}src/{"/".join(mod)}.rs'
    if os.path.exists(f) and re.search(rf'(?m)^pub (?:trait {name}\b|type {name} = Vec<)', open(f).read()):
        return False
    k = re.search(rf'(?m)^((?:#\[.*\]\n)*)pub struct {name}(?:<[^{{]*>)? \{{', open(f).read()) if os.path.exists(f) else None
    return not k or 'repr(C' in k.group(1)


shorter = {}                                            # structures without some of the last fields of C
overlaid = {}                                           # unions inside of structures, with members that are functions in Rust
for l in open(f'{ROOT}/port/rewritten.txt'):
    p = [x.strip() for x in l.split('|')]
    if len(p) > 1 and p[1].startswith('-') and any(name == p[0] for _, name in m.records):
        shorter.setdefault(p[0], set()).add(p[1][1:])
    elif len(p) > 1 and p[1].startswith('-'):
        overlaid.setdefault(p[0], set()).add(p[1][1:])
gone = {l.split('|')[0].strip() for l in open(f'{ROOT}/port/rewritten.txt') if '| gone |' in l}
for (mod, name), r in m.records.items():
    if name not in gone and e.keep(mod, name) and same_layout(mod, name):
        tag = name if (r['tag'] is None or r.get('typedef_off') is not None) else f'{r["kind"]} {name}'
        record(r['tu'], mod, name, r, f'(*({tag}*)0)')
for name, (mod, ty) in e.consts.items():
    if name in gone:
        continue
    tu = next((v['tu'] for (md, n), v in m.vars.items() if n == name and md == mod), None)
    tu = tu or next((v['tu'] for (md, _), v in m.enums.items() if md == mod and any(w['name'] == name for w in v['vals'])), None)
    if not tu:
        tu = mod[-1] if name in m.macros.get(mod[-1], {}) else next(t for t, d in m.macros.items() if name in d)
    if 'CStr' in ty or ty == '*const c_char':
        C[tu].append(f'S("{name}@{mod[-1]}", {name})')
        R.append(f'    string!(out, "{name}@{mod[-1]}", {rust(mod, name)});')
        count['strings'] += 1
    else:
        C[tu].append(f'K("{name}@{mod[-1]}", {name})')
        R.append(f'    konst!(out, "{name}@{mod[-1]}", {rust(mod, name)});')
        count['constants'] += 1
for (mod, name), v in m.vars.items():
    if not e.keep(mod, name) or name in g.MANUAL_VARS or name in e.consts and e.consts[name][0] == mod or not v['init'] or name == 'g_theInstance':
        continue
    if v['type'].endswith('SNCBIPackedScoreMatrix'):
        C[v['tu']].append(f'S("{name}.symbols", {name}.symbols)')
        R.append(f'    string!(out, "{name}.symbols", {rust(mod, name)}.symbols);')
        C[v['tu']].append(f'K("{name}.defscore", {name}.defscore)')
        R.append(f'    konst!(out, "{name}.defscore", {rust(mod, name)}.defscore);')
        C[v['tu']].append(f'P("{name}.scores", {name}.scores, 25 * 25 * sizeof(int))')
        R.append(f'    ptrtab!(out, "{name}.scores", {rust(mod, name)}.scores, 25 * 25 * 4);')
        count['tables'] += 1
        continue
    C[v['tu']].append(f'T("{name}@{mod[-1]}", {name})')
    R.append(f'    table!(out, "{name}@{mod[-1]}", {rust(mod, name)});')
    count['tables'] += 1

gen = os.path.join(ROOT, 'oracle/generated')
os.makedirs(gen, exist_ok=True)
statics = 0
fnames = []
for tu, path in tus.items():
    fns = sorted((md[-1], n) for (md, n), f in m.functions.items() if f['tu'] == tu)
    statics += len(fns)
    lines = C[tu]
    bits = [l for l in lines if l.startswith('B(')]
    s = f'/* Generated by tools/gen_checks.py. Includes the original file so its statics are reachable. */\n#include "{path}"\n#include "oracle.h"\n\n'
    for i, l in enumerate(bits):
        a = re.match(r'B\("(.*?)", "(.*?)", (.*), (\w+)\)$', l)
        s += f'BITFN({tu}_{i}, {a.group(3)}, {a.group(4)})\n'
    s += f'\nvoid oracle_report_{tu}(oracle_sink sink, void* ctx)\n{{\n'
    i = 0
    for l in lines:
        if l.startswith('B('):
            a = re.match(r'B\("(.*?)", "(.*?)",', l)
            s += f'    B("{a.group(1)}", "{a.group(2)}", {tu}_{i});\n'
            i += 1
        else:
            s += f'    {l};\n'
    s += '}\n\n/* Addresses of the functions here, static ones included, for comparison. */\n'
    for md, n in fns:
        s += f'void* const oracle_{md}__{n} = (void*){n};\n'
        fnames.append(f'oracle_{md}__{n}')
    open(f'{gen}/{tu}.c', 'w').write(s)
for f in os.listdir(gen):
    if f.endswith('.c') and f[:-2] not in tus:
        os.remove(f'{gen}/{f}')
with open(f'{ROOT}/oracle/src/generated.rs', 'w') as f:
    f.write('// Generated by tools/gen_checks.py.\nuse crate::Sink;\nuse core::ffi::c_void;\n\nunsafe extern "C" {\n')
    for tu in tus:
        f.write(f'    pub fn oracle_report_{tu}(sink: Sink, ctx: *mut c_void);\n')
    for n in fnames:
        f.write(f'    pub static {n}: *const c_void;\n')
    f.write('}\n\npub const REPORTS: &[unsafe extern "C" fn(Sink, *mut c_void)] = &[\n')
    for tu in tus:
        f.write(f'    oracle_report_{tu},\n')
    f.write('];\n')
with open(f'{ROOT}/tests/generated/report.rs', 'w') as f:
    f.write('// Generated by tools/gen_checks.py.\npub fn report(out: &mut Report) {\n' + '\n'.join(R) + '\n}\n')
count['functions exposed'] = statics
print(dict(count))
