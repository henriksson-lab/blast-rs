"""Reads the BLAST C core through clang's AST and builds a model of its declarations.

Positions come from clang, text (comments, macro names in array bounds, table
initialisers) from the original source, so nothing is retyped by hand.
"""
import glob, json, os, pickle, re, subprocess
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CXX = os.path.join(ROOT, 'reference/src/ncbi-blast-2.17.0+-src/c++')
CONFIG = os.path.join(ROOT, 'oracle/config')
CACHE = os.path.join(ROOT, 'target/port')
CFLAGS = ['-std=gnu18', '-fgnu89-inline', '-DNDEBUG', '-D_MT', '-D_REENTRANT',
          '-D_THREAD_SAFE', '-I' + CONFIG, '-I' + CXX + '/include', '-w']
CORE = 'algo/blast/core'
COMPO = 'algo/blast/composition_adjustment'


def translation_units():
    r = []
    for d in (CORE, COMPO):
        r += sorted(glob.glob(f'{CXX}/src/{d}/*.c'))
    r = [p for p in r if os.path.basename(p) != 'ncbi_erf.c']  # #included by ncbi_math.c
    r.append(f'{CXX}/src/util/tables/raw_scoremat.c')
    return r


def rel(p):
    return os.path.relpath(os.path.normpath(p), CXX)


def module_of(relpath):
    """'include/algo/blast/core/x.h' and 'src/algo/blast/core/x.c' -> ('algo','blast','core','x')"""
    m = re.match(r'(?:include|src)/((?:algo/blast/(?:core|composition_adjustment)|util/tables)/\w+)\.(?:h|c|inl)$', relpath)
    if m:
        return tuple(m.group(1).split('/'))
    if relpath == 'include/connect/ncbi_core.h':
        return ('connect', 'ncbi_core')
    return None


def snake(n):
    lead = '_' if n.startswith('_') else ''
    n = n.lstrip('_')
    n = re.sub(r'([A-Z]+)([A-Z][a-z])', r'\1_\2', n)
    n = re.sub(r'([a-z0-9])([A-Z])', r'\1_\2', n)
    return lead + re.sub('_+', '_', n).lower()


KW = set('as break const continue crate else enum extern false fn for if impl in let loop match mod move mut pub ref return self static struct super trait true type unsafe use where while async await dyn abstract become box do final macro override priv typeof unsized virtual yield try gen'.split())


def ident(n):
    n = snake(n)
    return n + '_' if n in KW else n


_src = {}


def text(relpath):
    """Source as latin-1, so indexes are clang's byte offsets."""
    if relpath not in _src:
        _src[relpath] = open(os.path.join(CXX, relpath), encoding='latin-1', newline='').read()
    return _src[relpath]


def _dump(tu):
    os.makedirs(CACHE, exist_ok=True)
    out = os.path.join(CACHE, os.path.basename(tu)[:-2] + '.ast.json')
    if not os.path.exists(out):
        with open(out + '.tmp', 'w') as f:
            subprocess.run(['clang', *CFLAGS, '-fsyntax-only', '-Xclang', '-ast-dump=json', tu], stdout=f, check=True)
        os.replace(out + '.tmp', out)
    d = subprocess.run(['clang', *CFLAGS, '-E', '-dM', tu], capture_output=True, text=True, check=True).stdout
    macros = {}
    for l in d.splitlines():
        m = re.match(r'#define (\w+)(\(.*?\))? ?(.*)', l)
        if m:
            macros[m.group(1)] = (m.group(2), m.group(3))
    return json.load(open(out)), macros


class Model:
    def __init__(self):
        self.records = {}    # (module, name) -> dict(name, tag, fields, file, off, tu)
        self.enums = {}
        self.typedefs = {}
        self.vars = {}
        self.functions = {}  # (module, name) -> dict
        self.macros = {}     # tu name -> clang -dM
        self.opaque = {}
        self.home = {}       # C name of type/constant -> [module]
        tus = translation_units()
        with ThreadPoolExecutor(6) as ex:
            for tu, (ast, mac) in zip(tus, ex.map(_dump, tus)):
                name = os.path.basename(tu)[:-2]
                self.macros[name] = mac
                self._tu(name, ast)

    def _tu(self, tu, ast):
        cur = [None]

        def upd(loc):
            for k in ('spellingLoc', 'expansionLoc'):
                if k in loc:
                    upd(loc[k])
            if 'file' in loc:
                cur[0] = loc['file']

        def enter(n):
            if 'loc' in n:
                upd(n['loc'])
            f = cur[0]
            for k in ('begin', 'end'):
                if k in n.get('range', {}):
                    upd(n['range'][k])
            return f

        def skim(n):
            enter(n)
            for c in n.get('inner', []):
                if c:
                    skim(c)

        def off(loc):
            return loc.get('offset', loc.get('expansionLoc', {}).get('offset'))

        def spell(loc):
            return loc.get('expansionLoc', loc)

        anon = {}      # record/enum id -> model entry awaiting a typedef name
        last_anon = [None]

        def record(n, f, name):
            fields, last = [], None
            for c in n.get('inner', []):
                enter(c)
                if c['kind'] == 'RecordDecl' and c.get('completeDefinition'):
                    last = record(c, f, c.get('name') or None)
                    if last['name']:
                        self._add(self.records, last, tu)
                elif c['kind'] == 'FieldDecl':
                    ty = c['type']['qualType']
                    e = dict(name=c['name'], type=ty, off=off(c['loc']), begin=off(spell(c['range']['begin'])),
                             end=off(spell(c['range']['end'])) + spell(c['range']['end']).get('tokLen', 0))
                    if c.get('isBitfield'):
                        e['bits'] = int(c['inner'][0]['value'])
                    if 'unnamed' in ty or 'anonymous' in ty:
                        last['name'] = None
                        e['nested'] = last
                    fields.append(e)
                    for g in c.get('inner', []):
                        skim(g)
                else:
                    for g in c.get('inner', []):
                        skim(g)
            return dict(kind=n['tagUsed'], name=name, tag=name, fields=fields, file=f,
                        off=off(spell(n['range']['begin'])), end=off(spell(n['range']['end'])))

        def enum(n, f):
            vals = []
            for c in n.get('inner', []):
                enter(c)
                if c['kind'] == 'EnumConstantDecl':
                    b, e = spell(c['range']['begin']), spell(c['range']['end'])
                    vals.append(dict(name=c['name'], begin=off(b), end=off(e) + e.get('tokLen', 0)))
                for g in c.get('inner', []):
                    skim(g)
            return dict(name=n.get('name'), vals=vals, file=f, off=off(spell(n['range']['begin'])), end=off(spell(n['range']['end'])))

        for n in ast['inner']:
            f = enter(n)
            r = rel(f) if f else ''
            mod = module_of(r)
            k = n['kind']
            if not mod or n.get('isImplicit'):
                for c in n.get('inner', []):
                    skim(c)
                continue
            if k == 'RecordDecl':
                if n.get('completeDefinition'):
                    e = record(n, r, n.get('name'))
                    anon[n['id']] = e
                    if e['name']:
                        self._add(self.records, e, tu)
                else:
                    self.opaque.setdefault(n['name'], dict(file=r, off=off(n['loc']), tu=tu))
            elif k == 'EnumDecl':
                e = enum(n, r)
                anon[n['id']] = e
                e['tu'] = tu
                key = (mod, e['name'] or e['vals'][0]['name'])
                self.enums.setdefault(key, e)
            elif k == 'TypedefDecl':
                for c in n.get('inner', []):
                    skim(c)
                own = None
                stack = list(n.get('inner', []))
                while stack:
                    c = stack.pop()
                    d = c.get('ownedTagDecl') or c.get('decl')
                    if d and d['id'] in anon:
                        own = anon[d['id']]
                        break
                    if c['kind'] in ('PointerType', 'FunctionProtoType', 'ConstantArrayType', 'ParenType'):
                        break
                    stack += c.get('inner', [])
                ty = n['type']['qualType']
                b = spell(n['range']['begin'])
                e = dict(name=n['name'], type=ty, file=r, off=off(b), end=off(spell(n['range']['end'])), loc=off(spell(n['loc'])))
                if own is not None and '*' not in ty:
                    if not own.get('name'):
                        own['name'] = n['name']
                        if 'fields' in own:
                            self._add(self.records, own, tu)
                        own['typedef_off'] = e['off']
                        continue
                    if own['name'] == n['name']:
                        own.setdefault('typedef_off', e['off'])
                        old = self.records.get((mod, own['name'])) or self.enums.get((mod, own['name']))
                        if old:
                            old.setdefault('typedef_off', e['off'])
                        continue
                self._add(self.typedefs, e, tu)
            elif k == 'VarDecl':
                for c in n.get('inner', []):
                    skim(c)
                if n.get('storageClass') == 'extern' and 'init' not in n:
                    continue
                e = dict(name=n['name'], type=n['type']['qualType'], init='init' in n, file=r,
                         off=off(spell(n['range']['begin'])), loc=off(spell(n['loc'])), static=n.get('storageClass') == 'static')
                self._add(self.vars, e, tu)
            elif k == 'FunctionDecl':
                body = any(c['kind'] == 'CompoundStmt' for c in n.get('inner', []))
                params = [(c.get('name', ''), c['type']['qualType']) for c in n.get('inner', []) if c['kind'] == 'ParmVarDecl']
                for c in n.get('inner', []):
                    skim(c)
                if body:
                    e = dict(name=n['name'], type=n['type']['qualType'], params=params, file=r, off=off(spell(n['loc'])),
                             static=n.get('storageClass') == 'static')
                    self._add(self.functions, e, tu)
            else:
                for c in n.get('inner', []):
                    skim(c)

    def _add(self, table, e, tu):
        mod = module_of(e['file'])
        key = (mod, e['name'])
        if key not in table:
            e['tu'] = tu
            table[key] = e


def load():
    """Model, cached until this file changes (the C sources are fixed at 2.17.0)."""
    p = os.path.join(CACHE, 'model.pickle')
    if os.path.exists(p) and os.path.getmtime(p) > os.path.getmtime(os.path.abspath(__file__)):
        return pickle.load(open(p, 'rb'))
    m = Model()
    pickle.dump(m, open(p, 'wb'))
    return m
