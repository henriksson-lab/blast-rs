"""One-time emitter: C declarations -> src/**.rs (types, constants, tables; no functions).

Existing module files are never overwritten unless --force is given, because after
this first pass the Rust files are maintained by hand.
"""
import collections, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cmodel import load, ROOT, CXX, module_of, ident, text

PRIM = {'Int1': 'i8', 'Uint1': 'u8', 'Int2': 'i16', 'Uint2': 'u16', 'Int4': 'i32', 'Uint4': 'u32', 'Int8': 'i64',
        'Uint8': 'u64', 'int': 'i32', 'unsigned int': 'u32', 'unsigned': 'u32', 'char': 'c_char', 'signed char': 'i8',
        'unsigned char': 'u8', 'short': 'i16', 'unsigned short': 'u16', 'long': 'c_long', 'unsigned long': 'c_ulong',
        'long long': 'i64', 'unsigned long long': 'u64', 'long double': 'f64', 'double': 'f64', 'float': 'f32', 'size_t': 'usize', 'void': 'c_void', 'FILE': 'c_void'}
CORE_ONLY = {'connect/ncbi_core': {'EMT_Lock', 'MT_LOCK', 'MT_LOCK_tag', 'FMT_LOCK_Handler', 'FMT_LOCK_Cleanup'}}
# Macros that are not values (compiler shims, aliases, code). Function-like macros are ported with their file's code.
MANUAL_MACROS = {'NCBI_RESTRICT', 'NCBI_INLINE', 'ASSERT', 'NCBI_XBLAST_EXPORT', 'NCBI_TABLES_EXPORT', 'STDERR_COMMA',
                 'NCBI_Erf', 'NCBI_ErfC', 'STD_AMINO_ACID_FREQS', 'PV_ARRAY_TYPE', 'F', 'strcasecmp', 'strdup', 'snprintf'}
MANUAL_VARS = {'s_FrequencyData': 'built by the MATRIX_DATA macro', 'Cond_func': 'table of functions',
               'redo_align_callbacks': 'table of functions'}


class Ty:
    def __init__(s, k, a=None, b=None, const=False):
        s.k, s.a, s.b, s.const = k, a, b, const


def parse_type(s):
    s = re.sub(r'\b(restrict|volatile|struct|enum|union)\b', ' ', s)
    tok = re.findall(r'\w+|\.\.\.|[*()\[\],]', s)
    pos = [0]
    peek = lambda k=0: tok[pos[0] + k] if pos[0] + k < len(tok) else None

    def take():
        pos[0] += 1
        return tok[pos[0] - 1]

    def ty():
        words, const = [], False
        while peek() and re.match(r'\w', peek()):
            w = take()
            if w == 'const':
                const = True
            else:
                words.append(w)
        return decl(Ty('base', ' '.join(words), const=const))

    def decl(t):
        while peek() == '*':
            take()
            t = Ty('ptr', t)
            while peek() == 'const':
                take()
                t.const = True
        group = None
        if peek() == '(' and peek(1) == '*':
            take()
            start, depth = pos[0], 1
            while depth:
                depth += {'(': 1, ')': -1}.get(take(), 0)
            group = (start, pos[0])
        suff = []
        while peek() in ('[', '('):
            if take() == '[':
                suff.append(('arr', int(take())))
                assert take() == ']'
            else:
                ps = []
                while peek() != ')':
                    ps.append(ty())
                    if peek() == ',':
                        take()
                take()
                suff.append(('fn', [p for p in ps if not (p.k == 'base' and p.a == 'void')]))
        for k, v in reversed(suff):
            t = Ty(k, t, v)
        if group:
            save = pos[0]
            pos[0] = group[0]
            t = decl(t)
            assert pos[0] == group[1] - 1, s
            pos[0] = save
        return t
    r = ty()
    assert pos[0] == len(tok), s
    return r


class Emitter:
    def __init__(self, model):
        self.m = model
        self.home = collections.defaultdict(list)
        self.items = collections.defaultdict(list)  # module -> [(file, off, text)]
        self.uses = collections.defaultdict(set)
        self.fn_typedefs = {e['name'] for e in model.typedefs.values() if parse_type(e['type']).k == 'fn'}
        self.manual = []
        self.consts = {}     # name -> (module, rust type)
        self.sync = set()
        self.macro_defs = []
        self.collect()

    # ---- names -----------------------------------------------------------
    def keep(self, mod, name):
        only = CORE_ONLY.get('/'.join(mod))
        return only is None or name in only

    def collect(self):
        for tbl in (self.m.records, self.m.typedefs, self.m.vars):
            for (mod, name), e in tbl.items():
                fwd = tbl is self.m.typedefs and re.sub(r'^(struct|union|enum) ', '', e['type']) == name
                if self.keep(mod, name) and not fwd:
                    self.home[name].append(mod)
        for (mod, _), e in self.m.enums.items():
            if e['name'] and self.keep(mod, e['name']):
                self.home[e['name']].append(mod)
            if self.keep(mod, e['name']):
                for v in e['vals']:
                    self.home[v['name']].append(mod)
        self.home['MT_LOCK_tag'].append(('connect', 'ncbi_core'))
        files = {}
        for d in ('include/algo/blast/core', 'src/algo/blast/core', 'include/algo/blast/composition_adjustment',
                  'src/algo/blast/composition_adjustment', 'include/util/tables', 'src/util/tables'):
            for f in sorted(os.listdir(f'{CXX}/{d}')):
                r = f'{d}/{f}'
                if module_of(r) and not (d == 'src/util/tables' and not re.match(r'sm_|raw_scoremat', f)):
                    files[r] = module_of(r)
        self.files = files
        for r, mod in files.items():
            s = text(r)
            for m in re.finditer(r'^[ \t]*#[ \t]*define[ \t]+(\w+)(\(?)((?:[^\n\\]|\\.|\\\r?\n)*)', s, re.M):
                name, paren, val = m.groups()
                val = re.sub(r'\\\r?\n', ' ', val)
                val = re.sub(r'/\*.*?(\*/|$)', '', val)
                val = re.sub(r'//.*', '', val).strip()
                if not val and not paren:
                    continue
                self.macro_defs.append((r, mod, name, bool(paren), val, m.start()))
                if not paren and name not in MANUAL_MACROS:
                    if mod not in self.home[name]:
                        self.home[name].append(mod)

    def resolve(self, name, mod):
        hs = self.home.get(name)
        assert hs, f'unknown name {name} in {mod}'
        if mod in hs:
            return name
        pick = hs[0]
        if len(hs) > 1:
            pick = [h for h in hs if h[-1] in ('ncbi_std', 'composition_constants')] or [hs[0]]
            pick = pick[0]
        self.uses[mod].add((pick, name))
        return name

    # ---- types -----------------------------------------------------------
    def rs(self, t, mod):
        if t.k == 'base':
            if t.a in PRIM:
                r = PRIM[t.a]
                if r.startswith('c_'):
                    self.uses[mod].add((('core', 'ffi'), r))
                return r
            return self.resolve(t.a, mod)
        if t.k == 'ptr':
            i = t.a
            if i.k == 'fn':
                return self.rs(i, mod)
            if i.k == 'base' and i.a in self.fn_typedefs:
                return self.resolve(i.a, mod)
            c = i
            while c.k == 'arr':
                c = c.a
            return ('*const ' if c.const else '*mut ') + self.rs(i, mod)
        if t.k == 'arr':
            return f'[{self.rs(t.a, mod)}; {t.b}]'
        ps = ', '.join(self.rs(p, mod) for p in t.b)
        ret = '' if t.a.k == 'base' and t.a.a == 'void' else ' -> ' + self.rs(t.a, mod)
        return f'Option<unsafe extern "C-unwind" fn({ps}){ret}>'

    def dims(self, t, src, name_end, mod):
        """Replace evaluated array sizes with the source expression where it names a constant."""
        out, p, node = [], name_end, t
        while node.k == 'arr':
            m = re.compile(r'\s*\[([^\]]*)\]').match(src, p)
            e = m.group(1).strip() if m else ''
            e = re.sub(r'/\*.*?\*/', '', e).strip()
            if m:
                p = m.end()
            if re.search(r'[A-Za-z_]', e) and 'sizeof' not in e:
                ids = re.findall(r'[A-Za-z_]\w*', e)
                if all(i in self.home for i in ids):
                    for i in ids:
                        self.resolve(i, mod)
                    e = re.sub(r'\s+', ' ', e)
                    wrapped = e if re.fullmatch(r'\w+', e) or re.fullmatch(r'\([^()]*\)', e) else f'({e})'
                    node.b = f'{wrapped} as usize'
            node = node.a
        return t

    # ---- comments ----------------------------------------------------------
    @staticmethod
    def doc(raw, indent):
        out = []
        raw = re.sub(r'^/\*+<?|\*+/$', '', raw.strip())
        raw = re.sub(r'^//+<?', '', raw)
        for l in raw.split('\n'):
            l = re.sub(r'^\s*\*(?!\*)\s?', '', l.replace('\t', '    ').rstrip()).strip() if not l.strip().startswith('*') else re.sub(r'^\s*\*+ ?', '', l.rstrip())
            out.append(l)
        while out and not out[0].strip():
            out.pop(0)
        while out and not out[-1].strip():
            out.pop()
        return ''.join(f'{indent}/// {l}'.rstrip() + '\n' for l in out)

    def doc_before(self, s, off, indent=''):
        p = off
        while p > 0 and s[p - 1].isspace():
            p -= 1
        if s[max(0, p - 2):p] == '*/':
            b = s.rfind('/*', 0, p - 2)
            c = s[b:p]
            if not c.startswith('/**<') and '$Id' not in c:
                line = s.rfind('\n', 0, b) + 1
                if not s[line:b].strip():
                    return self.doc(c, indent)
        return ''

    def doc_after(self, s, end, indent):
        m = re.compile(r'[^;,}\n]*[;,]?[ \t]*(?:\r?\n?\s*(/\*\*<.*?\*/)|[ \t]*(/\*.*?\*/)|[ \t]*(//[^\n]*))', re.S).match(s, end)
        if m:
            return self.doc(m.group(1) or m.group(2) or m.group(3), indent)
        return ''

    # ---- items ---------------------------------------------------------------
    def add(self, mod, f, off, txt):
        self.items[mod].append((f, off, txt))

    def record(self, e, mod, name, s, nested_doc=None):
        rows, extra, bits, impl = [], '', [], ''
        for i, f in enumerate(e['fields']):
            d = self.doc_before(s, f['begin'], '    ') + self.doc_after(s, f['end'], '    ')
            if 'bits' in f:
                bits.append((f, d))
                if i + 1 == len(e['fields']) or 'bits' not in e['fields'][i + 1]:
                    r, im = self.bitfield(name, bits)
                    rows.append(r)
                    impl += im
                    bits = []
                continue
            if f.get('nested'):
                sub = f'{name}_{f["name"]}'
                extra += self.record(f['nested'], mod, sub, s)
                rs = sub
            else:
                t = parse_type(f['type'])
                rs = self.rs(self.dims(t, s, f['off'] + len(f['name']), mod), mod)
            rows.append(f'{d}    pub {ident(f["name"])}: {rs},\n')
        names = [ident(f['name']) for f in e['fields']]
        assert len(set(names)) == len(names), name
        body = ''.join(rows)
        head = nested_doc if nested_doc is not None else f'/// Unnamed {e["kind"]} inside the C type.\n'
        return f'{head}#[repr(C)]\n#[derive(Clone, Copy)]\npub {e["kind"]} {name} {{\n{body}}}\n{impl}{chr(10) + extra if extra else ""}'

    def bitfield(self, rec, bits):
        assert sum(f['bits'] for f, _ in bits) <= 32
        fname = 'bits_' + '_'.join(ident(f['name']) for f, _ in bits)
        row = '    /// C bitfields: ' + ', '.join(f'`{f["name"]}:{f["bits"]}`' for f, _ in bits) + '.\n' + f'    pub {fname}: u32,\n'
        im, sh = f'\nimpl {rec} {{\n', 0
        for f, d in bits:
            w = f['bits']
            signed = parse_type(f['type']).a in ('int', 'Int4')
            t = 'i32' if signed else 'u32'
            n = ident(f['name'])
            get = f'((self.{fname} << {32 - sh - w}) as {t}) >> {32 - w}' if signed else f'(self.{fname} >> {sh}) & {hex((1 << w) - 1)}'
            im += f'{d}    #[inline(always)]\n    pub fn {n}(&self) -> {t} {{\n        {get}\n    }}\n'
            mask = ((1 << w) - 1) << sh
            im += f'    #[inline(always)]\n    pub fn set_{n}(&mut self, v: {t}) {{\n        self.{fname} = (self.{fname} & !{mask:#x}) | (((v as u32) << {sh}) & {mask:#x});\n    }}\n'
            sh += w
        return row, im + '}\n'

    def enum(self, e, mod, s):
        neg = any(re.search(r'=\s*\(?\s*-', re.sub(r'/\*.*?\*/', '', s[v['begin']:v['end']], flags=re.S)) for v in e['vals'])
        ty = e['name'] or 'i32'
        base = 'i32' if neg or not e['name'] else 'u32'
        out = ''
        d = self.doc_before(s, e.get('typedef_off', e['off']))
        if e['name']:
            out += f'{d}pub type {e["name"]} = {base};\n'
        prev = None
        for v in e['vals']:
            raw = re.sub(r'/\*.*?\*/', '', s[v['begin']:v['end']], flags=re.S)
            if '=' in raw:
                x = ' '.join(raw.split('=', 1)[1].split())
                for i in set(re.findall(r'[A-Za-z_]\w*', x)):
                    if re.search(r'\b0x', x) and i.startswith('x'):
                        continue
                    if i not in [w['name'] for w in e['vals']]:
                        self.resolve(i, mod)
                        x = re.sub(rf'\b{i}\b', f'({i} as {base})', x)
                if x.startswith('('):
                    d = 0
                    for j, c in enumerate(x):
                        d += {'(': 1, ')': -1}.get(c, 0)
                        if d == 0:
                            break
                    if j == len(x) - 1:
                        x = x[1:-1].strip()
            else:
                x = '0' if prev is None else f'{prev} + 1'
            prev = v['name']
            self.consts[v['name']] = (mod, base)
            out += self.doc_before(s, v['begin']) + self.doc_after(s, v['end'], '') + f'pub const {v["name"]}: {ty} = {x};\n'
        return out

    # ---- expressions and initialisers --------------------------------------------
    TOK = re.compile(r'\s+|/\*.*?\*/|//[^\n]*|"(?:[^"\\]|\\.)*"|\'(?:[^\'\\]|\\.)*\'|0[xX][0-9a-fA-F]+[uUlL]*|(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?[uUlLfF]*|\w+|<<|>>|.', re.S)

    def expr(self, x, mod, ty):
        out = []
        toks = [t for t in self.TOK.findall(x)]
        for t in toks:
            if re.match(r'0[xX]', t):
                t = t.rstrip('uUlL')
            elif re.match(r'[\d.]', t) and re.search(r'\d', t):
                isf = bool(re.search(r'[.eE]', t))
                t = t.rstrip('uUlLfF')
                if isf or ty == 'f64':
                    t = re.sub(r'\.(?=$|[eE])', '.0', t)
                    if t.startswith('.'):
                        t = '0' + t
                    if '.' not in t and 'e' not in t.lower():
                        t += '.0'
                else:
                    assert not re.match(r'0\d', t), t
            elif re.match(r"'", t):
                t = f"b{t}" if t != "'\\0'" else '0'
                t += f' as {ty}' if ty != 'u8' and t != '0' else ''
            elif re.match(r'[A-Za-z_]\w*$', t) and t not in ('double', 'int', 'const'):
                self.resolve(t, mod)
                k = self.consts.get(t)
                if k and k[1] != ty and ty in ('f64', 'u8', 'i16', 'u32', 'i32', 'u16', 'i8'):
                    t = f'{t} as {ty}'
            out.append(t)
        r = ''.join(out)
        r = re.sub(r'\(\s*(double|int)\s*\)\s*', '', r)
        return r

    def init(self, t, s, off, mod):
        """Translate a C initialiser at s[off:], keeping comments and line structure."""
        toks, p = [], off
        while p < len(s):
            m = self.TOK.match(s, p)
            p = m.end()
            if m.group() == ';':
                break
            toks.append(m.group())
        i = [0]
        ws = lambda x: x.isspace() or x.startswith('/*') or x.startswith('//')

        def skip():
            r = ''
            while i[0] < len(toks) and ws(toks[i[0]]):
                r += toks[i[0]].replace('\t', '    ').replace('\r', '')
                i[0] += 1
            return r

        def peek():
            j = i[0]
            while j < len(toks) and ws(toks[j]):
                j += 1
            return toks[j] if j < len(toks) else None

        def value(t):
            pre = skip()
            if t.k == 'base' and t.a in [e['name'] for e in self.m.typedefs.values()] and t.a not in PRIM:
                e = [e for e in self.m.typedefs.values() if e['name'] == t.a][0]
                return pre + value(parse_type(e['type'])).lstrip()
            rec = None
            if t.k == 'base':
                rec = next((r for (_, n), r in self.m.records.items() if n == t.a), None)
            if t.k == 'arr' or rec:
                if t.k == 'arr' and peek().startswith('"'):
                    lit = toks[i[0]]
                    i[0] += 1
                    n = len(eval('b' + lit)) + 1
                    pad = t.b - len(eval('b' + lit))
                    assert pad >= 0
                    bs = ', '.join(str(b) for b in list(eval('b' + lit)) + [0] * pad)
                    return f'{pre}[{bs}] /* {lit} */'
                braces = peek() == '{'
                assert t.k != 'base' or braces, 'brace elision in struct'
                if braces:
                    i[0] += 1
                out, n = '', 0
                want = t.b if t.k == 'arr' else len(rec['fields'])
                while n < want and peek() != '}':
                    if t.k == 'arr':
                        out += value(t.a)
                    else:
                        f = rec['fields'][n]
                        lead = skip()
                        out += f'{lead}{ident(f["name"])}: ' + value(parse_type(f['type'])).lstrip()
                    n += 1
                    if braces or n < want:
                        out += skip()
                        if peek() == ',':
                            i[0] += 1
                            out += ','
                        elif n < want:
                            assert peek() == '}', (peek(), n, want)
                if braces:
                    tail = skip()
                    assert peek() == '}', (peek(), n, want)
                    i[0] += 1
                    out += tail
                if n < want:
                    assert t.k == 'arr' and t.a.k == 'base', ('short initialiser', n, want)
                    z = '0.0' if self.rs(t.a, mod) == 'f64' else '0'
                    out = out.rstrip()
                    out += ('' if out.endswith(',') else ',') + ' /* C zero-fills the rest */' + ''.join(('\n    ' if k % 32 == 0 else ' ') + z + ',' for k in range(want - n)) + '\n'
                if t.k == 'arr':
                    return f'{pre}[{out}]'
                self.resolve(t.a, mod)
                return f'{pre}{t.a} {{{out}}}'
            x, depth = '', 0
            while i[0] < len(toks):
                c = toks[i[0]]
                if depth == 0 and c in (',', '}'):
                    break
                if c.startswith('/*') and depth == 0 and x.strip():
                    break
                depth += {'(': 1, ')': -1}.get(c, 0)
                x += c
                i[0] += 1
            assert '#' not in x, x
            tail = x[len(x.rstrip()):]
            x = x.strip()
            if t.k == 'ptr':
                if x.startswith('"'):
                    x = re.sub(r'"\s*"', '', x)  # C joins adjacent literals
                    return f'{pre}c{x}.as_ptr(){tail}'
                if x in ('NULL', '0'):
                    return f'{pre}core::ptr::null{"" if t.a.const else "_mut"}(){tail}'
                self.resolve(x, mod)
                return f'{pre}(&raw const {x}).cast(){tail}'
            return pre + self.expr(x, mod, self.rs(t, mod)) + tail
        r = value(t)
        rest = skip()
        assert peek() is None, toks[i[0]:i[0] + 5]
        return r.strip() + (' ' + rest.strip() if '/*' in rest else '')

    def var(self, e, mod, s):
        n = e['name']
        t = parse_type(e['type'])
        d = self.doc_before(s, e['off'])
        if not e['init']:
            t0 = self.rs(t, mod)
            assert t.k == 'ptr', e
            return f'{d}pub static mut {n}: {t0} = core::ptr::null_mut();\n'
        eq = s.index('=', e['loc'])
        val = self.init(t, s, eq + 1, mod)
        self.dims(t, s, e['loc'] + len(n), mod)
        ty = self.rs(t, mod)
        if n == 'g_theInstance':
            return f'{d}pub static mut {n}: {ty} = {val};\n'
        base = t
        while base.k == 'arr':
            base = base.a
        if t.k == 'arr' or (base.k == 'base' and base.a == 'SNCBIPackedScoreMatrix'):
            return f'{d}pub static {n}: {ty} = {val};\n'
        self.consts[n] = (mod, ty)
        return f'{d}pub const {n}: {ty} = {val};\n'

    def run(self):
        m = self.m
        # integer/float macros
        seen = set()
        for r, mod, name, fnlike, val, off in self.macro_defs:
            if fnlike or name in MANUAL_MACROS:
                self.manual.append((r, name, 'function-like macro' if fnlike else 'compiler shim or alias', val))
                continue
            live = [t for t, d in m.macros.items() if name in d and d[name][0] is None]
            if (mod, name) in seen or not live:
                if not live:
                    self.manual.append((r, name, 'not defined in our configuration', val))
                continue
            real = m.macros[mod[-1]][name][1] if name in m.macros.get(mod[-1], {}) else m.macros[live[0]][name][1]
            if re.sub(r'\s', '', real) != re.sub(r'\s', '', val):
                self.manual.append((r, name, f'other branch active: {real}', val))
                continue
            seen.add((mod, name))
            if val.startswith('"'):
                ty, x = "&core::ffi::CStr", 'c' + val
            else:
                ids = [i for i in re.findall(r'(?<![\w.])[A-Za-z_]\w*', val)]
                fl = re.search(r'(?<![\w.])(\d+\.\d*|\.\d+|\d+[eE]-?\d)', val) and not val.lower().startswith('0x') or any(self.consts.get(i, (0, 0))[1] == 'f64' for i in ids)
                ty = 'f64' if fl else 'u32' if re.search(r'\d[uU]\b', val) else 'c_char' if val.startswith("'") else 'Boolean' if name in ('TRUE', 'FALSE') else 'i32'
                if ty == 'c_char':
                    self.uses[mod].add((('core', 'ffi'), 'c_char'))
                try:
                    x = self.expr(val, mod, ty)
                except AssertionError as ex:
                    self.manual.append((r, name, f'not a plain value: {ex}', val))
                    continue
                x = re.sub(r'^\(([^()]*)\)$', r'\1', x)
                if ty == 'Boolean':
                    self.resolve('Boolean', mod)
            self.consts[name] = (mod, ty)
            s = text(r)
            eol = off
            self.add(mod, r, off, self.doc_before(s, off) + self.doc_macro(s, off) + f'pub const {name}: {ty} = {x};\n')
        for (mod, _), e in m.enums.items():
            if self.keep(mod, e['name']):
                self.add(mod, e['file'], e['off'], self.enum(e, mod, text(e['file'])))
        for (mod, name), e in m.records.items():
            if self.keep(mod, name):
                s = text(e['file'])
                self.add(mod, e['file'], e['off'], self.record(e, mod, name, s, self.doc_before(s, e.get('typedef_off', e['off']))))
        for (mod, name), e in m.typedefs.items():
            if not self.keep(mod, name):
                continue
            t = parse_type(e['type'])
            if t.k == 'base' and t.a == name:
                continue
            s = text(e['file'])
            self.dims(t, s, e['loc'] + len(name), mod)
            self.add(mod, e['file'], e['off'], f'{self.doc_before(s, e["off"])}pub type {name} = {self.rs(t, mod)};\n')
        self.add(('connect', 'ncbi_core'), 'include/connect/ncbi_core.h', 0,
                 '/// Opaque, as in C: only the toolkit sees inside.\n#[repr(C)]\npub struct MT_LOCK_tag {\n    _private: [u8; 0],\n}\n')
        for (mod, name), e in m.vars.items():
            if name in MANUAL_VARS:
                self.manual.append((e['file'], name, MANUAL_VARS[name], ''))
                continue
            try:
                self.add(mod, e['file'], e['off'], self.var(e, mod, text(e['file'])))
            except AssertionError as ex:
                raise SystemExit(f'{name}: {ex!r}')
        self.add(('util', 'tables', 'raw_scoremat'), 'include/util/tables/raw_scoremat.h', 10**9,
                 '// SAFETY: only ever points at immutable statics.\nunsafe impl Sync for SNCBIPackedScoreMatrix {}\n')

    def doc_macro(self, s, off):
        m = re.compile(r'[^\n]*?/\*\*<(.*?)\*/', re.S).match(s, off)
        return self.doc('/**<' + m.group(1) + '*/', '') if m else ''

    def write(self, force):
        tree = collections.defaultdict(set)
        mods = set(self.items) | set(self.files.values())
        kept = 0
        for mod in sorted(mods):
            path = os.path.join(ROOT, 'src', *mod) + '.rs'
            for i in range(len(mod)):
                tree[mod[:i]].add(mod[i])
            srcs = sorted({r for r, md in self.files.items() if md == mod} | {f for f, _, _ in self.items[mod]})
            out = '//! Port of ' + ' and '.join(f'`{x}`' for x in srcs) + ' (NCBI BLAST+ 2.17.0).\n\n'
            by = collections.defaultdict(set)
            for h, n in self.uses[mod]:
                by[h].add(n)
            for h in sorted(by, key=lambda h: (h[0] != 'core', h)):
                p = '::'.join(h) if h == ('core', 'ffi') else 'crate::' + '::'.join(h)
                ns = sorted(by[h])
                out += f'use {p}::{ns[0] if len(ns) == 1 else "{" + ", ".join(ns) + "}"};\n'
            last = None
            for f, _, t in sorted(self.items[mod], key=lambda x: (x[0].startswith('src/') + x[0].endswith('.c'), x[0], x[1])):
                if f != last:
                    out += f'\n// ===== {f} =====\n'
                    last = f
                out += '\n' + t
            os.makedirs(os.path.dirname(path), exist_ok=True)
            if os.path.exists(path) and not force:
                kept += 1
                continue
            open(path, 'w', encoding='utf-8').write(out)
        for pre, kids in tree.items():
            if pre:
                p = os.path.join(ROOT, 'src', *pre, 'mod.rs')
                open(p, 'w').write(''.join(f'pub mod {k};\n' for k in sorted(kids)))
        print(f'{len(mods)} modules, {kept} already present and left alone')


if __name__ == '__main__':
    e = Emitter(load())
    e.run()
    e.write('--force' in sys.argv)
    with open(os.path.join(ROOT, 'port/not_generated.txt'), 'w') as f:
        f.write('Declarations the generator deliberately left for hand translation.\n\n')
        for r, n, why, val in sorted(e.manual):
            f.write(f'{r}: {n}: {why}{": " + val[:100] if val else ""}\n')
    print(len(e.manual), 'left for hand translation, see port/not_generated.txt')
