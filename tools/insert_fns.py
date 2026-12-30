"""Usage: insert_fns.py module < fragment.rs

Puts translated functions into src/.../module.rs in the C file's order and copies
the C doc comment above each. A fragment is a series of items, each starting at
column 0 with `pub unsafe extern "C" fn`, `#[inline...]`, or `macro_rules!`.
"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_types as g
from cmodel import load, ROOT, ident, module_of, text

m = load()
e = g.Emitter(m)
stem = sys.argv[1]
mod = next(md for md in set(e.files.values()) | {k[0] for k in m.functions} if md[-1] == stem)
path = f'{ROOT}/' + ('src/' if mod[0] == 'algo' else 'ncbi-toolkit/src/') + '/'.join(mod) + '.rs'
rank = lambda f: f.startswith('src/') + f.endswith('.c')
pos = {}
for tbl in (m.records, m.typedefs, m.vars):
    for (md, n), x in tbl.items():
        if md == mod:
            pos[n] = (rank(x['file']), x['off'])
for (md, _), x in m.enums.items():
    if md == mod:
        for n in [x['name']] + [v['name'] for v in x['vals']]:
            pos[n] = (rank(x['file']), x['off'])
for r, md, n, _, _, off in e.macro_defs:
    if md == mod:
        pos.setdefault(n, (rank(r), off))
fns = {ident(n): x for (md, n), x in m.functions.items() if md == mod}


def cdoc(x):
    d = e.doc_before(text(x['file']), start(x))
    if d and 'for description' not in d:
        return d
    for r, md in e.files.items():
        if r.endswith('.h') and md == mod:
            s = text(r)
            k = re.search(rf'(?m)^[^\n*/#]*\b{x["name"]}\s*\(', s)
            if k:
                p = k.start()
                prev = s.rfind('\n', 0, max(p - 1, 0)) + 1   # return type or export macro on its own line
                while re.match(r'\s*(NCBI_\w*EXPORT|extern|[\w ]+\*?)\s*$', s[prev:p]):
                    p, prev = prev, s.rfind('\n', 0, max(prev - 1, 0)) + 1
                return e.doc_before(s, p) or d
    return d


def start(x):
    """Offset where the definition's own text begins (type line included)."""
    s, p = text(x['file']), x['off']
    p = s.rfind('\n', 0, p) + 1
    while True:
        q = s.rfind('\n', 0, max(p - 1, 0)) + 1
        if q == p or not re.match(r'\s*(static|extern|NCBI_INLINE|const|[\w]+)[\w \*\t]*\r?$', s[q:p].rstrip('\n')) or not s[q:p].strip():
            return p
        p = q


src = open(path, encoding='utf-8').read()
item = re.compile(r'(?m)^(?:pub )?(?:unsafe extern "C(?:-unwind)?" fn|const|static mut|static|struct|union|type|macro_rules!) (\w+)')
frag = sys.stdin.read()
parts = [p for p in re.split(r'(?m)^(?=(?:#\[|pub |macro_rules!))', frag)]
use = ''
blocks, pend = [], ''
for p in parts:
    k = item.search(p)
    if k:
        blocks.append((k.group(1), (pend + p).rstrip() + '\n'))
        pend = ''
    else:
        pend += p
assert not pend.strip(), pend
for name, body in blocks:
    if name in fns:
        x = fns[name]
        where = (rank(x['file']), x['off'])
        doc = cdoc(x)
    else:
        assert name in pos, f'{name} is not in the C file'
        where, doc = pos[name], ''
    pos[name] = where
    doc = ''.join(re.sub(r'^/// ?', '// ', l) if body.startswith('macro_rules') else l for l in doc.splitlines(True))
    old = re.search(rf'(?ms)^(?:(?://|#\[)[^\n]*\n)*(?:pub unsafe extern "C(?:-unwind)?" fn|macro_rules!) {name}\b.*?^}}\n(?:pub\(crate\) use {name};\n)?\n?', src)
    if old:
        src = src[:old.start()] + src[old.end():]
    at = None
    for k in item.finditer(src):
        q = pos.get(k.group(1)) or (fns.get(k.group(1)) and (rank(fns[k.group(1)]['file']), fns[k.group(1)]['off']))
        if q and q > where:
            at = k.start()
            break
    if at is None:
        src = src.rstrip('\n') + '\n\n' + doc + body
    else:
        while True:                             # step over that item's docs and attributes
            q = src.rfind('\n', 0, at - 1) + 1
            if re.match(r'(///|//(?! =====)|#\[)', src[q:at]):
                at = q
            else:
                break
        src = src[:at] + doc + body + '\n' + src[at:]
open(path, 'w', encoding='utf-8').write(src)
print(path[len(ROOT) + 1:], ':', ', '.join(n for n, _ in blocks))
