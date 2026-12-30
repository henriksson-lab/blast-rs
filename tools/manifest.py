"""Writes port/manifest.csv: every C function in bottom-up porting order.

CCC reads preprocessed source, split back into its original files so that header
functions appear once. clang's IR is the cross-check: any function or direct call
CCC misses is an error, not a warning.
"""
import collections, csv, json, os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cmodel import load, translation_units, module_of, rel, ident, text, CFLAGS, CACHE, ROOT

CCC = f'{ROOT}/target/ccc/target/release/ccc-rs'
EXP, IR = f'{CACHE}/expanded', f'{CACHE}/ir'
for d in (EXP, IR):
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)


def one(tu):
    n = os.path.basename(tu)[:-2]
    pre = subprocess.run(['clang', *CFLAGS, '-E', tu], capture_output=True, text=True, errors='replace', check=True).stdout
    parts, cur = collections.defaultdict(list), None
    for l in pre.split('\n'):
        k = re.match(r'# (\d+) "(.*?)"', l)
        if k:
            cur = rel(k.group(2)) if k.group(2).startswith('/') else None
        elif cur and module_of(cur):
            parts[cur].append(l)
    subprocess.run(['clang', *CFLAGS, '-O0', '-S', '-emit-llvm', tu, '-o', f'{IR}/{n}.ll'], check=True)
    return n, parts


with ThreadPoolExecutor(6) as ex:
    res = list(ex.map(one, translation_units()))
done = set()
for n, parts in res:
    for f, ls in parts.items():
        if f not in done:
            done.add(f)
            p = f'{EXP}/{f}'.replace('.inl', '.h')  # CCC only reads .c and .h
            os.makedirs(os.path.dirname(p), exist_ok=True)
            open(p, 'w').write('\n'.join(ls))
subprocess.run([CCC, 'analyze', EXP, '-l', 'c', '--recurse', '-o', f'{CACHE}/ccc.json'], check=True, capture_output=True)
rep = json.load(open(f'{CACHE}/ccc.json'))

m = load()
key = {}                                   # (tu or None, name) -> manifest key
for (mod, n), f in m.functions.items():
    key[(mod, n)] = f
by_name = collections.defaultdict(list)
for (mod, n) in key:
    by_name[n].append(mod)


def target(name, frm):
    ms = by_name.get(name)
    if not ms:
        return None
    return (frm, name) if frm in ms else (ms[0], name)


ccc_fn, ccc_edge, loc = set(), set(), {}
for f in rep['functions']:
    mod = module_of(os.path.relpath(f['location']['file'], EXP))
    ccc_fn.add((mod, f['name']))
    loc[(mod, f['name'])] = f['metrics']['loc_code']
    for c in f['calls']:
        t = target(c['callee'], mod)
        if t:
            ccc_edge.add(((mod, f['name']), t))

ir_edge, addr, indirect, ir_fn = set(), set(), collections.Counter(), set()
tables = collections.defaultdict(set)
for tu in translation_units():
    n, cur = os.path.basename(tu)[:-2], None
    here = module_of(rel(tu))
    lines = open(f'{IR}/{n}.ll', errors='replace').read().split('\n')
    for l in lines:                         # tables of functions
        if l.startswith('@'):
            g = re.match(r'@([\w.]+)', l).group(1)
            tables[(n, g)] = {t for t in (target(x, here) for x in re.findall(r'ptr @([\w.]+)', l)) if t}
    for l in lines:
        d = re.match(r'define .*?@"?([\w.$]+)"?\(', l)
        if d:
            cur = target(d.group(1), here)
            ir_fn.add(cur)
            continue
        if l.startswith('}'):
            cur = None
        if not cur:
            continue
        c = re.search(r'\bcall\b[^@%]*@([\w.$]+)\(', l)
        rest = l
        if c:
            t = target(c.group(1), cur[0])
            if t:
                ir_edge.add((cur, t))
            rest = l[c.end():]
        elif re.search(r'\bcall\b[^@]*%\w+\(', l):
            indirect[cur] += 1
        for g in re.findall(r'@([\w.$]+)', rest):
            t = target(g, cur[0])
            if t:
                addr.add((cur, t))
            for t in tables.get((n, g), ()):
                addr.add((cur, t))

fail = [('function', x) for x in set(key) - ccc_fn] + [('call', x) for x in ir_edge - ccc_edge]
print(f'{len(key)} functions, {len(ir_edge)} direct calls, {len(addr)} address-taken uses, {sum(indirect.values())} indirect call sites')
print(f'CCC missed {len(fail)}; clang has no body for {len(set(key) - ir_fn)}')
if fail:
    sys.exit(repr(fail[:10]))

deps = collections.defaultdict(set)
for a, b in ir_edge | addr:
    deps[a].add(b)
# Tarjan: emits callees before callers, with recursion groups together
idx, low, stack, on, order, groups = {}, {}, [], set(), [], {}
sys.setrecursionlimit(10000)


def visit(v):
    idx[v] = low[v] = len(idx)
    stack.append(v); on.add(v)
    for w in sorted(deps[v]):
        if w not in idx:
            visit(w); low[v] = min(low[v], low[w])
        elif w in on:
            low[v] = min(low[v], idx[w])
    if low[v] == idx[v]:
        g = []
        while True:
            w = stack.pop(); on.discard(w); g.append(w)
            if w == v:
                break
        if len(g) > 1:
            for w in g:
                groups[w] = min(x[1] for x in g)
        order.extend(sorted(g))


for v in sorted(key):
    if v not in idx:
        visit(v)
pos = {v: i for i, v in enumerate(order)}
for a in key:
    for b in deps[a]:
        assert pos[b] < pos[a] or a == b or groups.get(a) == groups.get(b) != None, (a, b)
level = {}
for v in order:
    level[v] = 1 + max([level[w] for w in deps[v] if w in level and w != v], default=-1)
rust = collections.Counter((v[0], ident(v[1])) for v in order)
assert max(rust.values()) == 1, 'rename collision'
os.makedirs(f'{ROOT}/port', exist_ok=True)
with open(f'{ROOT}/port/manifest.csv', 'w', newline='') as f:
    w = csv.writer(f, lineterminator='\n')
    w.writerow('order level c_name rust_name c_file c_line rust_file static loc recursion_group indirect_calls calls takes_address_of'.split())
    for i, v in enumerate(sorted(order, key=lambda v: (level[v], pos[v]))):
        e = key[v]
        line = text(e['file']).count('\n', 0, e['off']) + 1
        w.writerow([i, level[v], v[1], ident(v[1]), e['file'], line, ('src/' if v[0][0] == 'algo' else 'ncbi-toolkit/src/') + '/'.join(v[0]) + '.rs', int(e['static']), loc[v],
                    groups.get(v, 'self' if v in deps[v] else ''), indirect[v] or '',
                    ' '.join(sorted(b[1] for a, b in ir_edge if a == v)), ' '.join(sorted(b[1] for a, b in addr if a == v))])
lv = collections.Counter(level.values())
print('levels:', dict(sorted(lv.items())), '| recursion groups:', sorted(set(groups.values())))
