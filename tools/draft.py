"""Drafts Rust from the C function bodies, using clang's syntax tree.

Every implicit C conversion is explicit in the tree, so types, signedness and
widths are exact. Names of constants and macros, comments and statement order are
kept. What it cannot express is left as `MANUAL!(...)`, which does not compile.

  draft.py --all            draft every function that src/ does not have yet
  draft.py module [CName..] print drafts to stdout
"""
import bisect, collections, glob, json, os, pickle, re, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_types as g
from cmodel import load, ROOT, CACHE, CFLAGS, ident, module_of, rel, text, translation_units

INT = {'bool': (1, 0), 'i8': (8, 1), 'u8': (8, 0), 'i16': (16, 1), 'u16': (16, 0), 'i32': (32, 1), 'u32': (32, 0),
       'i64': (64, 1), 'u64': (64, 0), 'isize': (64, 1), 'usize': (64, 0)}
FLT = {'f32', 'f64'}
PREC = {'*': 70, '/': 70, '%': 70, '+': 60, '-': 60, '<<': 50, '>>': 50, '&': 45, '^': 44, '|': 43}
CMP = {'==', '!=', '<', '>', '<=', '>='}
SYS = {'DBL_MAX': ('f64::MAX', 'f64'), 'DBL_MIN': ('f64::MIN_POSITIVE', 'f64'), 'DBL_EPSILON': ('f64::EPSILON', 'f64'),
       'INT_MAX': ('i32::MAX', 'i32'), 'INT_MIN': ('i32::MIN', 'i32'), 'HUGE_VAL': ('HUGE_VAL', 'f64'), 'UINT_MAX': ('u32::MAX', 'u32')}
MATH = {'exp', 'log', 'sin', 'pow', 'log10', 'acos', 'fprintf', 'fopen', 'fclose', 'fgets'}     # declared in c_compat
# Function-like C macros that exist in Rust as inline functions of the same name: argument types, result type.
FNM = {'NCBI2NA_UNPACK_BASE': (['i32', 'i32'], 'i32'), 'UNPACK_BASE': (['*const u8', 'i32'], 'i32'),
       'PV_TEST': (['*mut u32', 'i64', 'i32'], 'u32'), 'PV_SET': (['*mut u32', 'i64', 'i32'], '()'),
       'JUMPER_EDIT_BLOCK_ADD': (['*mut JumperPrelimEditBlock', 'JumperOpType'], '()'),
       'JOP_TO_OP': (['JumperOpType'], 'EGapAlignOpType'), 'JOP_TO_NUM': (['JumperOpType'], 'i32'),
       'IR_DIAG': (['u32', 'u32'], 'u32'), 'IR_KEY': (['u32'], 'u32'), 'IR_LOCATE': (['*mut ir_diag_hash', 'u32', 'u32'], '*mut ir_hash_entry'),
       'CONTAINED_IN_HSP': (['i32'] * 6, 'Boolean'), 'KAPPA_CONTAINED_IN_HSP': (['i32'] * 6, 'bool'),
       'KAPPA_SIGN': (['i32'], 'i32'), 'CMP': (['?', '?'], 'i32'), 'MB_HSP_CLOSE': (['i32'] * 5, 'bool')}
# Statement macros, with the local variables they use.
STM = {'MB_ACCESS_HITS': 'mb_lt, index, total_hits, max_hits, offset_pairs, scan_range',
       'MB_ACCESS_HITS2': 'mb_lt, index, index2, total_hits, max_hits, offset_pairs, scan_range',
       'SMALL_NA_ACCESS_HITS': 'index, total_hits, max_hits, scan_range, offset_pairs, overflow'}
METHOD = {'fabs': 'abs', 'sqrt': 'sqrt', 'floor': 'floor', 'ceil': 'ceil', 'abs': 'abs'}


# ---------------------------------------------------------------- syntax trees
def trees(tu):
    """{(file, name): FunctionDecl} of one translation unit, locations resolved."""
    name = os.path.basename(tu)[:-2]
    out = f'{CACHE}/{name}.fns.pickle'
    if os.path.exists(out) and os.path.getmtime(out) > os.path.getmtime(os.path.abspath(__file__)) - 1e9:
        return pickle.load(open(out, 'rb'))
    flags = [f for f in CFLAGS if f != '-DNDEBUG'] + ['-UNDEBUG', '-D_FORTIFY_SOURCE=0']
    ast = json.loads(subprocess.run(['clang', *flags, '-fsyntax-only', '-Xclang', '-ast-dump=json', tu], capture_output=True, check=True).stdout)
    cur = ['']

    def one(l):
        if 'file' in l:
            cur[0] = l['file']
        return (cur[0], l.get('offset', -1), l.get('tokLen', 0))

    def loc(l):
        if 'spellingLoc' in l or 'expansionLoc' in l:
            s = one(l.get('spellingLoc', {}))
            return (one(l['expansionLoc']), s, True)
        s = one(l)
        return (s, s, False)

    def walk(n):
        if 'loc' in n:
            n['loc'] = loc(n['loc'])
        if 'range' in n:
            n['b'], n['e'] = loc(n['range']['begin']), loc(n['range']['end'])
            del n['range']
        for c in n.get('array_filler', []):
            walk(c)
        for c in n.get('inner', []):
            if c:
                walk(c)
    fns = {}
    for n in ast['inner']:
        walk(n)
        if n['kind'] == 'FunctionDecl' and any(c['kind'] == 'CompoundStmt' for c in n.get('inner', [])):
            r = rel(n['loc'][0][0])
            if module_of(r):
                fns[(r, n['name'])] = n
    pickle.dump(fns, open(out, 'wb'))
    return fns


class X:
    """A Rust expression: text, precedence, canonical type; `lit` for integer literals; `base` under a cast."""
    __slots__ = 's p t lit base disp'.split()

    def __init__(self, s, p, t, lit=None, base=None):
        self.s, self.p, self.t, self.lit, self.base = s, p, t, lit, base


def par(x, p):
    return f'({x.s})' if x.p < p else x.s


class Draft:
    def __init__(self):
        self.m = load()
        self.e = g.Emitter(self.m)
        self.scan_src()
        self.e.home['BlastHSPListLinkedList'].append(('algo', 'blast', 'core', 'blast_kappa'))   # local to a function in C
        self.fnmod = collections.defaultdict(list)
        for (md, n), x in self.m.functions.items():
            self.fnmod[n].append(md)
        self.regions = collections.defaultdict(list)
        self.objlike = set()
        for r, md, n, fn, val, off in self.e.macro_defs:
            s = text(r)
            k = re.compile(r'[ \t]*#[ \t]*define[ \t]+\w+' + (r'\([^)]*\)' if fn else '') + r'(?:[ \t]|\\\r?\n)*').match(s, off)
            end = k.end()
            stop = re.compile(r'(?:[^\n\\]|\\.|\\\r?\n)*').match(s, end).end()
            body = re.sub(r'/\*.*?\*/', lambda c: ' ' * len(c.group()), s[end:stop], flags=re.S)
            toks = [t.start() + end for t in re.finditer(r'\w+|[^\s\w\\]', body)]
            if toks:
                self.regions[r].append((off, stop, n, fn, toks[0], toks[-1], md))
            if not fn:
                self.objlike.add(n)
        for r in self.regions:
            self.regions[r].sort()
        self.bits = {(n, f['name']) for (_, n), x in self.m.records.items() for f in x['fields'] if 'bits' in f}

    def scan_src(self):
        self.alias, self.const, self.statics, self.have, self.macros = {}, {}, {}, set(), set()
        for f in glob.glob(f'{ROOT}/src/**/*.rs', recursive=True):
            md = tuple(os.path.relpath(f, ROOT)[4:-3].split('/'))
            s = open(f, encoding='utf-8').read()
            for k in re.finditer(r'(?m)^pub type (\w+) = (.*?);', s):
                self.alias[k.group(1)] = k.group(2)
            for k in re.finditer(r'(?m)^pub const (\w+): (.*?) =', s):
                self.const[(md, k.group(1))] = self.const[k.group(1)] = k.group(2)
            for k in re.finditer(r'(?m)^pub static (mut )?(\w+): (.*) = ', s):
                self.statics[(md, k.group(2))] = self.statics[k.group(2)] = (bool(k.group(1)), k.group(3))
            for k in re.finditer(r'(?m)^pub unsafe extern "C" fn (\w+)', s):
                self.have.add((md, k.group(1)))
            for k in re.finditer(r'(?m)^\s*macro_rules! (\w+)', s):
                self.macros.add(k.group(1))
        self.alias.update(c_char='i8', c_long='i64', c_ulong='u64', c_int='i32')

    # ------------------------------------------------------------ types
    def canon(self, r):
        for _ in range(6):
            n = re.sub(r'\b[A-Za-z_]\w*\b', lambda k: self.alias.get(k.group(), k.group()), r)
            if n == r:
                break
            r = n
        return r

    def rt(self, q):
        """Rust type, as written, for a C type string."""
        if q in ('unsigned long', 'size_t'):
            return 'usize'
        r = self.e.rs(g.parse_type(q), self.mod)
        return r

    def ct(self, n):
        ty = n['type']
        q = ty['qualType']
        try:
            return self.rt(q)
        except (AssertionError, ValueError, TypeError):
            return self.rt(ty.get('desugaredQualType', q))

    def is_ptr(self, t):
        return t.startswith('*')

    def is_fnptr(self, t):
        return t.startswith('Option<')

    # ------------------------------------------------------------ conversion
    def conv(self, x, want):
        w = self.canon(want)
        if x.t == w or w == 'c_void' and x.t == '()':
            return x
        if x.lit is not None:
            if w in INT:
                bits, sg = INT[w]
                lo, hi = (-(1 << bits - 1), (1 << bits - 1) - 1) if sg else (0, (1 << bits) - 1)
                if lo <= x.lit <= hi and w != 'bool':
                    return x
                if x.lit < 0 and not sg:
                    return X(f'{x.s}i{max(bits, 32)} as {want}', 80, w)
                return X(f'{x.s} as {want}', 80, w)
            if w in FLT:
                return X((x.s if not x.s.startswith('0x') else str(x.lit)) + '.0', x.p, w)
            if self.is_ptr(w):
                return self.null(want)
        if self.is_ptr(w):
            if x.t == 'null':
                return self.null(want)
            if self.is_fnptr(x.t):
                k = re.fullmatch(r'Some\((\w+)\)', x.s)
                if k:
                    return X(f'{k.group(1)} as *const () as {want}', 80, w)
                return X(f'core::mem::transmute::<{x.t}, {want}>({x.s})', 100, w)
            if not self.is_ptr(x.t):
                return X(f'{par(self.conv(x, "usize"), 80)} as {want}', 80, w)
            cx, tx = x.t.split(' ', 1)
            cw, tw = w.split(' ', 1)
            s = par(x, 100)
            if cx == '*const' and cw == '*mut':
                s += '.cast_mut()'
            if tx != tw:
                s += f'.cast::<{want.split(" ", 1)[1]}>()'
            elif cx == '*mut' and cw == '*const':
                return X(x.s, x.p, x.t, base=x.base)
            return X(s, 100, w if cx != '*mut' or tx == tw else '*mut ' + tw)
        if self.is_fnptr(w):
            if x.t == 'null':
                return X('None', 100, w)
            if self.is_ptr(x.t):
                return X(f'core::mem::transmute::<{x.t}, {want}>({x.s})', 100, w)
            return X(x.s, x.p, w)
        if x.t == 'null':
            return X('0', 100, 'lit', 0)
        if self.is_ptr(x.t):
            return X(f'{par(x, 80)} as usize as {want}', 80, w)
        if x.base is not None and self.collapses(x.base.t, x.t, w):
            return self.conv(x.base, want)
        if (x.t in INT or x.t in FLT) and (w in INT or w in FLT):
            if x.t == 'bool' and w in FLT:
                return X(f'{par(x, 80)} as i32 as {want}', 80, w)
            y = x
            return X(f'{par(y, 80)} as {want}', 80, w, base=x)
        return X(x.s, x.p, w)

    @staticmethod
    def collapses(a, b, c):
        if a not in INT or b not in INT:
            return False
        (ab, asg), (bb, bs) = INT[a], INT[b]
        holds = bb >= ab and (bs or not asg) and (bs == asg or bb > ab)
        if c in FLT:
            return holds
        return c in INT and (holds or INT[c][0] <= bb) and c != 'bool'

    def null(self, want):
        f = 'null' if self.canon(want).startswith('*const') else 'null_mut'
        self.use('core::ptr', f)
        return X(f + '()', 100, self.canon(want))

    def use(self, path, name):
        self.uses.add((path, name))

    # ------------------------------------------------------------ macros
    def region(self, loc):
        f, o, _ = loc[1]
        rs = self.regions.get(rel(f)) if f else None
        if not rs or not loc[2]:
            return None
        k = bisect.bisect_right(rs, (o, 1 << 60)) - 1
        return rs[k] if k >= 0 and rs[k][0] <= o < rs[k][1] else None

    def exp_text(self, loc):
        f, o, l = loc[0]
        r = rel(f)
        return text(r)[o:o + l] if not r.startswith('..') else ''

    def named(self, n):
        """The constant whose whole expansion this node is, or None."""
        if not n['b'][2]:
            return None
        if n['b'][0] == n['e'][0]:
            t = self.exp_text(n['b'])
            if t in SYS:
                if t == 'HUGE_VAL':
                    self.use('crate::c_compat', t)
                return X(SYS[t][0], 100, SYS[t][1])
            if t in self.const and t in self.objlike:
                return self.constant(t)
        a, z = self.region(n['b']), self.region(n['e'])
        if a and a == z and not a[3] and a[2] in self.const:
            s = text(rel(n['b'][1][0]))
            lead = re.sub(r'\s', '', s[a[4]:n['b'][1][1]])
            tail = re.sub(r'\s', '', s[n['e'][1][1] + n['e'][1][2]:a[5] + 1])
            if set(lead) <= {'('} and set(tail) <= {')'}:
                return self.constant(a[2])
        return None

    def constant(self, name):
        self.e.resolve(name, self.mod)
        md = self.mod if (self.mod, name) in self.const else None
        t = self.const[(md, name)] if md else self.const[name]
        if 'CStr' in t:
            return X(name + '.as_ptr()', 100, '*const i8')
        return X(name, 100, self.canon(t))

    def fnmacro(self, n):
        a = self.region(n['b'])
        if not a or not a[3] or n['b'][1][1] != a[4]:
            return None
        z = self.region(n['e'])
        if z != a or n['e'][1][1] != a[5]:
            return None
        name, c = a[2], n
        while c['kind'] == 'ParenExpr':
            c = c['inner'][0]
        if c['kind'] == 'ConditionalOperator' and name in ('MIN', 'MAX', 'ABS', 'SIGN', 'BLAST_CMP'):
            q, yes, no = c['inner']
            t = self.ct(c)
            if name in ('MIN', 'MAX'):
                args = [no, yes] if name == 'MIN' else [yes, no]
            elif name == 'ABS':
                args = [yes]
            else:
                q = self.bare(q)
                args = q['inner'][:1 if name == 'SIGN' else 2]
                t = self.ct(q['inner'][0])
            xs = [self.conv(self.ex(y), t) for y in args]
            self.use('crate::algo::blast::core::' + ('blast_def' if name == 'BLAST_CMP' else 'ncbi_std'), name)
            if all(x.lit is not None for x in xs):
                xs[0] = X(f'{xs[0].s}{self.canon(t)}', 100, self.canon(t))
            return X(f'{name}({", ".join(x.s for x in xs)})', 100, 'i32' if name in ('SIGN', 'BLAST_CMP') else self.canon(t))
        return None

    def callmac(self, n):
        """A whole call of a C macro that Rust has under the same name."""
        b, e = n['b'], n['e']
        if not (b[2] and e[2] and b[0] == e[0]) or b[0][1] in self.active:
            return None
        name = self.exp_text(b)
        if name not in FNM:
            return None
        want, ret = FNM[name]
        s, p = text(rel(b[0][0])), b[0][1] + len(name)
        p = s.index('(', p) + 1
        spans, depth, a = [], 0, p
        while True:
            c = s[p]
            if c in '([':
                depth += 1
            elif c == ')' and depth == 0 or c == ',' and depth == 0:
                toks = [(a + k.start(), k.group()) for k in re.finditer(r'\w+|->|\+\+|--|[^\s\w]', s[a:p])]
                spans.append((toks[0][0], toks[-1][0]))
                a = p + 1
                if c == ')':
                    break
            elif c in ')]':
                depth -= 1
            p += 1

        def find(m, sp):
            if m.get('b') and m['kind'] not in ('ImplicitCastExpr',) and (m['b'][1][1], m['e'][1][1]) == sp and m['b'][1][0] == b[0][0]:
                return m
            for c in m.get('inner', []):
                r = c and find(c, sp)
                if r:
                    return r
        args = [find(n, sp) for sp in spans]
        if None in args or len(args) != len(want):
            return None
        self.active.add(b[0][1])
        xs = [self.ex(a) for a in args]
        if '?' in want:
            t = next((x.t for x in xs if x.lit is None), 'i32')
            want = [t] * len(want)
        out = [self.short(self.conv(x, w).s) for x, w in zip(xs, want)]
        self.active.discard(b[0][1])
        md = next(d[1] for d in self.e.macro_defs if d[2] == name and (d[1] == self.mod or name not in [q[2] for q in self.e.macro_defs if q[1] == self.mod]))
        if md != self.mod:
            self.use('crate::' + '::'.join(md), name)
        for w in want:
            if re.search(r'[A-Z]|ir_', w):
                self.rtname(w)
        return X(f'{name}({", ".join(out)})', 100, self.canon(ret))

    def rtname(self, w):
        for k in re.findall(r'[A-Z]\w+|ir_\w+', w):
            self.e.resolve(k, self.mod)

    # ------------------------------------------------------------ expressions
    @staticmethod
    def bare(n, casts=False):
        while n['kind'] == 'ParenExpr' or n['kind'] == 'ConstantExpr' or casts and n['kind'] in ('ImplicitCastExpr', 'CStyleCastExpr'):
            n = n['inner'][0]
        return n

    def const_expr(self, n):
        n = self.bare(n, True)
        k = n['kind']
        if k in ('IntegerLiteral', 'FloatingLiteral', 'CharacterLiteral', 'UnaryExprOrTypeTraitExpr'):
            return True
        if k == 'DeclRefExpr':
            return n['referencedDecl']['kind'] == 'EnumConstantDecl'
        if k in ('BinaryOperator', 'UnaryOperator') and n['opcode'] not in ('=', ',', '&', '++', '--') or k == 'ConditionalOperator':
            return all(self.const_expr(c) for c in n['inner']) and not (k == 'UnaryOperator' and n['opcode'] == '*')
        return False

    def fuse(self, l, r, sub, t):
        """clang's rule for contracting a product and a sum in one expression."""
        def mul(n):
            n = self.bare(n)
            neg = False
            if n['kind'] == 'UnaryOperator' and n['opcode'] == '-':
                n, neg = self.bare(n['inner'][0]), True
            if n['kind'] == 'BinaryOperator' and n['opcode'] == '*' and not self.const_expr(n):
                return n['inner'][0], n['inner'][1], neg
            return None
        val = lambda n: self.conv(self.ex(n), t) if isinstance(n, dict) else n
        neg = lambda x: X('-' + par(x, 90), 90, x.t)
        lm, rm = isinstance(l, dict) and mul(l), mul(r)
        if lm and not lm[2] or lm and not (rm and not rm[2]):
            a, b, nm = lm
            a, b, c = val(a), val(b), val(r)
            if nm:
                a = neg(a)
            if sub:
                c = neg(c)
        elif rm:
            a, b, nm = rm
            a, b, c = val(a), val(b), val(l)
            if nm != sub:
                a = neg(a)
        else:
            return None
        self.use('crate::c_compat', 'fmuladd')
        self.fused += 1
        return X(f'fmuladd({a.s}, {b.s}, {c.s})', 100, t)

    def ex(self, n):
        k = n['kind']
        if k not in ('ImplicitCastExpr', 'CStyleCastExpr', 'ConstantExpr') and '_hoisted' not in n:
            x = self.named(n) or self.fnmacro(n) or self.callmac(n)
            if x:
                return x
        return getattr(self, 'x_' + k, self.x_manual)(n)

    def x_manual(self, n):
        return X(f'MANUAL!("{n["kind"]}")', 100, '?')

    def x_ParenExpr(self, n):
        return self.ex(n['inner'][0])
    x_ConstantExpr = x_ParenExpr

    def x_IntegerLiteral(self, n):
        v = int(n['value'])
        f, o, l = n['b'][1]
        s = ''
        if not rel(f).startswith('..'):
            s = text(rel(f))[o:o + l]
        if re.fullmatch(r'0[xX][0-9a-fA-F]+[uUlL]*', s):
            s = re.sub('[uUlL]+$', '', s)
        else:
            s = str(v)
        return X(s, 100, 'lit', v)

    def x_CharacterLiteral(self, n):
        v = n['value']
        if 32 <= v < 127 and v not in (39, 92):
            return X('i32::from(b\'%c\')' % v, 100, 'i32', base=X("b'%c'" % v, 100, 'u8'))
        if v in (10, 9, 13, 39, 92):
            return X('i32::from(%s)' % {10: "b'\\n'", 9: "b'\\t'", 13: "b'\\r'", 39: "b'\\''", 92: "b'\\\\'"}[v], 100, 'i32', base=X({10: "b'\\n'", 9: "b'\\t'", 13: "b'\\r'", 39: "b'\\''", 92: "b'\\\\'"}[v], 100, 'u8'))
        return X(str(v), 100, 'lit', v)

    def x_FloatingLiteral(self, n):
        f, o, l = n['b'][1]
        s = text(rel(f))[o:o + l] if not rel(f).startswith('..') else str(n['value'])
        s = re.sub('[fFlL]$', '', s)
        s = re.sub(r'^\.', '0.', s)
        s = re.sub(r'\.(?=[eE]|$)', '.0', s)
        if not re.search(r'[.eE]', s):
            s += '.0'
        return X(s, 100, self.canon(self.ct(n)))

    def x_StringLiteral(self, n):
        s = n['value']
        if 'reference/src' in s:
            s = '"' + s.rsplit('/', 1)[1]
        s = re.sub(r'\\(?![nrt0\\"x])', r'\\\\', s)
        self.lits = True
        return X(f'c{s}.as_ptr()', 100, '*const i8')

    def x_DeclRefExpr(self, n):
        d = n['referencedDecl']
        nm = d['name']
        if nm == '__stderrp' or nm == '__stdoutp':
            self.use('crate::c_compat', nm)
            return X(nm, 100, '*mut c_void')
        if d['kind'] == 'EnumConstantDecl':
            return self.constant(nm)
        if d['kind'] == 'FunctionDecl':
            return X(self.fname(nm), 100, 'fn')
        if d['id'] in self.names:
            t = self.vtypes[d['id']]
            return X(self.names[d['id']], 100, self.canon(t))
        if nm in self.statics:
            self.e.resolve(nm, self.mod)
            st = self.statics.get((self.mod, nm)) or self.statics[nm]
            return X(nm, 100, self.canon(st[1]))
        if nm in self.const:
            return self.constant(nm)
        return X(f'MANUAL!("variable {nm}")', 100, self.canon(self.ct(n)))

    def fname(self, nm):
        r = ident(nm)
        if nm in self.fnmod:
            md = self.fnmod[nm]
            if self.mod not in md:
                self.use('crate::' + '::'.join(md[0]), r)
            return r
        if nm == 's_BlastCheckBestEvalue':        # only in C debug builds
            return r
        if nm.startswith('MT_LOCK_'):
            self.use('crate::connect::ncbi_core', r)
            return r
        if nm == 'expl':
            nm = 'exp'
        if nm in MATH:
            self.use('crate::c_compat', nm)
            return nm
        self.use('libc', nm)
        return nm

    def x_MemberExpr(self, n):
        b = n['inner'][0]
        x = self.ex(b)
        rec = re.sub(r'^\*\w+ ', '', x.t)
        f = ident(n['name'])
        t = f'{rec}_{f}' if 'unnamed' in n['type']['qualType'] else self.canon(self.ct(n))
        s = f'(*{par(x, 90)}).{f}' if n.get('isArrow') else f'{par(x, 100)}.{f}'
        if (rec, n['name']) in self.bits:
            return X(s + '()', 100, t)
        return X(s, 100, t)

    def x_ArraySubscriptExpr(self, n):
        a, i = n['inner']
        t = self.canon(self.ct(n))
        ab = self.bare(a)
        ix = self.ex(i)
        if ab['kind'] == 'ImplicitCastExpr' and ab['castKind'] == 'ArrayToPointerDecay' and self.bare(ab['inner'][0])['kind'] != 'StringLiteral':
            x = self.ex(ab['inner'][0])
            et = re.match(r'\[(.*); .*\]$', x.t)
            return X(f'{par(x, 100)}[{self.conv(ix, "usize").s}]', 100, et.group(1) if et else t)
        x = self.ex(a)
        return X('*' + self.at(x, ix, i), 90, x.t.split(' ', 1)[1] if self.is_ptr(x.t) else t)

    def unsigned(self, ix):
        y = ix
        while y.base is not None and y.t in INT and self.collapses(y.base.t, y.t, 'isize'):
            y = y.base
        return y.t in INT and not INT[y.t][1]

    def at(self, x, ix, node=None, neg=False):
        s = par(x, 100)
        if ix.lit is not None:
            v = -ix.lit if neg else ix.lit
            return f'{s}.{"add" if v >= 0 else "sub"}({abs(v)})'
        if self.unsigned(ix):
            return f'{s}.{"sub" if neg else "add"}({self.conv(ix, "usize").s})'
        y = self.conv(ix, 'isize')
        return f'{s}.offset({"-" + par(y, 90) if neg else y.s})'

    def x_UnaryOperator(self, n):
        o, c = n['opcode'], n['inner'][0]
        t = self.canon(self.ct(n))
        if o == '!':
            return X(*self.nott(c), 'bool')
        if o == '*':
            x = self.ex(c)
            if self.is_fnptr(x.t):
                return x
            return X('*' + par(x, 90), 90, x.t.split(' ', 1)[1] if self.is_ptr(x.t) else t)
        if o == '&':
            b = self.bare(c)
            if b['kind'] == 'DeclRefExpr' and b['referencedDecl']['kind'] == 'FunctionDecl':
                return X(f'Some({self.ex(b).s})', 100, t)
            if b['kind'] == 'ArraySubscriptExpr':
                a = self.bare(b['inner'][0])
                if not (a['kind'] == 'ImplicitCastExpr' and a['castKind'] == 'ArrayToPointerDecay'):
                    x = self.ex(a)
                    return X(self.at(x, self.ex(b['inner'][1])), 100, x.t)
            if b['kind'] == 'UnaryOperator' and b['opcode'] == '*':
                return self.ex(b['inner'][0])
            x = self.ex(c)
            m = 'const' if t.startswith('*const') or self.immut(b) or re.match(r'const\b[^*]*$', c['type']['qualType']) else 'mut'
            return X(f'&raw {m} {par(x, 90)}', 90, f'*{m} {x.t}')
        if o in ('++', '--'):
            x = self.ex(c)
            nm = ('post_' if n.get('isPostfix') else 'pre_') + ('inc' if o == '++' else 'dec')
            self.use('crate::c_compat', nm)
            return X(f'{nm}!({x.s})', 100, x.t)
        x = self.ex(c)
        if o == '-':
            if x.lit is not None:
                return X('-' + x.s, 90, 'lit', -x.lit)
            x = self.conv(x, self.ct(n))
            if INT.get(t, (0, 1))[1] == 0:
                return X(f'{par(x, 100)}.wrapping_neg()', 100, t)
            return X('-' + par(x, 90), 90, t)
        if o == '~':
            x = self.conv(x, self.ct(n))
            if x.lit is not None:
                x = X(x.s + self.canon(self.ct(n)), 100, t)
            return X('!' + par(x, 90), 90, t)
        if o in ('+', '__extension__'):
            return x
        return self.x_manual(n)

    def immut(self, n):
        """Is this lvalue inside a Rust `static` that is not `mut`?"""
        while True:
            n = self.bare(n)
            if n['kind'] == 'DeclRefExpr':
                d = n['referencedDecl']
                if d['id'] in self.names:
                    return d['id'] in self.ro
                s = self.statics.get((self.mod, d['name'])) or self.statics.get(d['name'])
                return bool(s) and not s[0]
            if n['kind'] == 'MemberExpr' and not n.get('isArrow'):
                n = n['inner'][0]
            elif n['kind'] == 'ArraySubscriptExpr' and self.bare(n['inner'][0]).get('castKind') == 'ArrayToPointerDecay':
                n = self.bare(n['inner'][0])['inner'][0]
            else:
                return False

    def x_ImplicitCastExpr(self, n):
        ck, c = n.get('castKind'), n['inner'][0]
        if ck in ('LValueToRValue', 'BuiltinFnToFnPtr'):
            return self.ex(c)
        if ck == 'NullToPointer':
            return X('null', 100, 'null')
        if ck == 'FunctionToPointerDecay':
            b = self.bare(c)
            if b['kind'] == 'DeclRefExpr':
                return X(f'Some({self.ex(c).s})', 100, self.canon(self.ct(n)))
            return self.ex(c)
        if ck == 'ArrayToPointerDecay':
            b = self.bare(c)
            if b['kind'] == 'StringLiteral':
                return self.ex(b)
            x = self.ex(c)
            el = re.match(r'\[(.*); .*\]$', x.t)
            el = el.group(1) if el else self.canon(self.ct(n)).split(' ', 1)[1]
            ro = self.immut(c)
            if ro:
                return X(f'{par(x, 100)}.as_ptr()', 100, '*const ' + el)
            if b['kind'] == 'DeclRefExpr' and b['referencedDecl']['id'] in self.names:
                return X(f'{x.s}.as_mut_ptr()', 100, '*mut ' + el)
            if self.canon(self.ct(n)).startswith('*const'):
                return X(f'(&raw const {par(x, 90)}).cast::<{el}>()', 100, '*const ' + el)
            return X(f'(&raw mut {par(x, 90)}).cast::<{el}>()', 100, '*mut ' + el)
        if ck == 'ToVoid':
            return self.ex(c)
        x = self.ex(c)
        if ck == 'NoOp' and not self.is_ptr(x.t):
            return x
        return self.conv(x, self.ct(n))
    x_CStyleCastExpr = x_ImplicitCastExpr

    def x_UnaryExprOrTypeTraitExpr(self, n):
        if n['name'] != 'sizeof':
            return self.x_manual(n)
        if 'argType' in n:
            t = self.rt(n['argType']['qualType'])
        else:
            c = self.bare(n['inner'][0])
            t = self.rt(c['type']['qualType'])
            if t.startswith('['):
                return X(f'size_of_val(&{par(self.ex(c), 90)})', 100, 'usize')
        return X(f'size_of::<{t}>()', 100, 'usize')

    def x_InitListExpr(self, n):
        t = self.ct(n)
        els = [c for c in n.get('array_filler', []) if c['kind'] != 'ImplicitValueInitExpr'] or n.get('inner', [])
        zero = all(self.zero(c) for c in els)
        if t.startswith('['):
            if zero:
                return X(self.zeroed(t), 100, self.canon(t))
            count = int(re.search(r'\[(\d+)\]', n['type']['qualType']).group(1))
            et = re.match(r'\[(.*); .*\]$', t).group(1)
            items = [self.conv(self.ex(c), et).s for c in els]
            z = self.zeroed(et)
            items += [z] * (count - len(items))
            return X('[' + ', '.join(items) + ']', 100, self.canon(t))
        if zero:
            return X('core::mem::zeroed()', 100, self.canon(t))
        rec = next(x for (_, nm), x in self.m.records.items() if nm == self.canon(t))
        fs = []
        for f, c in zip(rec['fields'], els):
            ft = self.rt(f['type'])
            fs.append(f'{ident(f["name"])}: ' + (self.zeroed(ft) if c['kind'] == 'ImplicitValueInitExpr' else self.conv(self.ex(c), ft).s))
        return X(f'{t} {{ {", ".join(fs)} }}', 100, self.canon(t))

    def zero(self, n):
        n = self.bare(n, True)
        return n['kind'] == 'ImplicitValueInitExpr' or n['kind'] == 'IntegerLiteral' and int(n['value']) == 0 or n['kind'] == 'InitListExpr' and all(
            self.zero(c) for c in n.get('array_filler', []) + n.get('inner', []))

    def zeroed(self, t):
        c = self.canon(t)
        if c in INT:
            return '0'
        if c in FLT:
            return '0.0'
        if self.is_ptr(c):
            return self.null(t).s
        if self.is_fnptr(c):
            return 'None'
        k = re.match(r'\[(.*); (.*)\]$', t)
        if k and self.canon(k.group(1)) in INT.keys() | FLT:
            return f'[{self.zeroed(k.group(1))}; {k.group(2)}]'
        return 'core::mem::zeroed()'

    def x_ImplicitValueInitExpr(self, n):
        return X(self.zeroed(self.ct(n)), 100, self.canon(self.ct(n)))

    def x_ConditionalOperator(self, n):
        c, a, b = n['inner']
        t = self.ct(n)
        xa, xb = self.fnas(self.conv(self.ex(a), t)), self.fnas(self.conv(self.ex(b), t))
        if xa.lit is not None and xb.lit is not None:
            r = X(f'if {self.cond(c)} {{ {xa.s} }} else {{ {xb.s} }}', 0, 'i32')
            r.t = self.canon(t)
            return r
        if self.is_ptr(xa.t) and xa.t != xb.t:
            w = self.canon(t)
            xa, xb = [X(par(y, 100) + '.cast_const()', 100, w) if y.t.startswith('*mut') and w.startswith('*const') else y for y in (xa, xb)]
        return X(f'if {self.cond(c)} {{ {xa.s} }} else {{ {xb.s} }}', 0, self.canon(t))

    def x_CallExpr(self, n):
        f = self.bare(n['inner'][0], True)
        args = n['inner'][1:]
        t = self.canon(self.ct(n)) if n['type']['qualType'] != 'void' else '()'
        nm = f['referencedDecl']['name'] if f['kind'] == 'DeclRefExpr' and f['referencedDecl']['kind'] == 'FunctionDecl' else None
        if nm == '__sfree':
            a = self.bare(args[0], True)
            if a['kind'] == 'UnaryOperator' and a['opcode'] == '&':
                self.use('crate::algo::blast::core::blast_def', 'sfree')
                y, q = self.ex(a['inner'][0]), self.bare(a['inner'][0])
                if q['kind'] == 'MemberExpr' and q.get('isArrow'):
                    o = self.ex(q['inner'][0])
                    if o.t.startswith('*const'):        # C casts the const away
                        y.s = y.s.replace(f'(*{par(o, 90)})', f'(*{par(o, 100)}.cast_mut())', 1)
                return X(f'sfree!({y.s})', 100, '()')
        if nm == '__builtin_expect':
            return self.ex(args[0])
        if nm == '__builtin_huge_val':
            self.use('crate::c_compat', 'HUGE_VAL')
            return X('HUGE_VAL', 100, 'f64')
        xs = []
        for a in args:
            w = self.ct(a)
            x = self.conv(self.ex(a), w)
            xs.append(x)
        if nm in METHOD:
            x = xs[0]
            if re.fullmatch(r'[\d.e-]+', x.s):
                x = X(x.s + self.canon(self.ct(args[0])), 100, self.canon(self.ct(args[0])))
            return X(f'{par(x, 100)}.{METHOD[nm]}()', 100, x.t)
        s = ', '.join(self.short(x.s) for x in xs)
        if nm:
            if nm.startswith('__builtin') or nm.startswith('__') and nm not in self.fnmod:
                return X(f'MANUAL!("{nm}")', 100, t)
            return X(f'{self.fname(nm)}({s})', 100, t)
        x = self.ex(n['inner'][0])
        return X(f'({par(x, 100)}.unwrap_unchecked())({s})', 100, t)

    @staticmethod
    def short(s):
        """Casts whose target the context already fixes."""
        return re.sub(r'\.cast::<[^()]*>\(\)$', '.cast()', s)

    def lv(self, n):
        return self.ex(n)

    def x_BinaryOperator(self, n):
        o = n['opcode']
        l, r = n['inner']
        if o == '=':
            if n.get('_hoisted'):
                return self.ex(l)
            x = self.ex(l)
            return X(f'{{ {self.assign(n)} {x.s} }}', 0, x.t)
        if o == ',':
            return X(f'{{ {" ".join(self.effect(l))} {self.ex(r).s} }}', 0, self.canon(self.ct(n)))
        if o in CMP or o in ('&&', '||'):
            return X(*self.condp(n), 'bool')
        t = self.ct(n)
        w = self.canon(t)
        lt, rt_ = self.canon(self.ct(l)), self.canon(self.ct(r))
        if self.is_ptr(lt) and self.is_ptr(rt_):
            return X(f'{par(self.ex(l), 100)}.offset_from({self.ex(r).s})', 100, 'isize')
        if self.is_ptr(lt):
            x = self.ex(l)
            return X(self.at(x, self.ex(r), r, o == '-'), 100, x.t)
        if self.is_ptr(rt_):
            x = self.ex(r)
            return X(self.at(x, self.ex(l), l), 100, x.t)
        if o in '+-' and w in FLT:
            x = self.fuse(l, r, o == '-', w)
            if x:
                return x
        return self.arith(o, self.ex(l), self.ex(r), t)

    def arith(self, o, a, b, t):
        w = self.canon(t)
        p = PREC[o]
        if o in ('<<', '>>'):
            a = self.conv(a, t)
            if a.lit is not None and (b.lit is None or w != 'i32'):
                a = X(f'{a.s}{w}' if a.lit >= 0 else f'({a.s}{w})', 100, w)
            if b.base is not None and b.base.t in INT:
                b = b.base
            r = X(f'{par(a, p)} {o} {par(b, p + 1)}', p, w)
        elif o in ('&', '|', '^') and self.narrow(a, b):
            a, b, w = self.narrow(a, b)
            r = X(f'{par(a, p)} {o} {par(b, p + 1)}', p, w)
        else:
            a, b = self.conv(a, t), self.conv(b, t)
            if a.lit is not None and b.lit is not None:
                a = X(a.s + ('' if w == 'i32' else w), a.p, 'lit')
            r = X(f'{par(a, p)} {o} {par(b, p + 1)}', p, w)
        if re.search(r'\bas \w+$', par(a, p)) and o == '<<':
            r.s = f'({a.s}) {o} {par(b, p + 1)}'
        return r

    def narrow(self, a, b):
        """Both operands widened from one type (or a literal that fits): work in that type."""
        def base(x):
            y = x
            while y.base is not None and y.t in INT and y.base.t in INT and self.collapses(y.base.t, y.t, 'i64') and INT[y.t][0] >= INT[y.base.t][0]:
                y = y.base
            return y
        x, y = base(a), base(b)
        for u, v in ((x, y), (y, x)):
            if u.t in INT and u.t != 'bool' and v.lit is not None:
                bits, sg = INT[u.t]
                lo, hi = (-(1 << bits - 1), (1 << bits - 1) - 1) if sg else (0, (1 << bits) - 1)
                if lo <= v.lit <= hi:
                    return x, y, u.t
        if x.t == 'i8' and y.s.startswith("b'"):
            self.use('core::ffi', 'c_char')
            return x, X(y.s + ' as c_char', 80, 'i8'), 'i8'
        if y.t == 'i8' and x.s.startswith("b'"):
            return self.narrow(b, a)[1::-1] + ('i8',)
        if x.t == y.t and x.t in INT and x.t != 'bool':
            return x, y, x.t
        return None

    def x_CompoundAssignOperator(self, n):
        x = self.ex(n['inner'][0])
        return X(f'{{ {self.compound(n)} {x.s} }}', 0, x.t)

    # ------------------------------------------------------------ conditions
    def cond(self, n):
        return self.condp(n)[0]

    def condp(self, n):
        """(text, precedence) of a C truth value as a Rust bool."""
        n0 = n
        while n['kind'] in ('ParenExpr', 'ConstantExpr') and not (self.fnmacro(n) or self.named(n)) or n['kind'] in ('ImplicitCastExpr', 'CStyleCastExpr') and n.get('castKind') == 'IntegralCast' and self.boolish(n['inner'][0]):
            n = n['inner'][0]
        if n['kind'] == 'ConditionalOperator' and not (self.named(n) or self.fnmacro(n) or self.callmac(n)):
            c, a, b = n['inner']
            va, vb = self.ex(a), self.ex(b)
            if {va.s, vb.s} <= {'TRUE', 'FALSE', '1', '0'} and va.s != vb.s:      # c ? TRUE : FALSE
                return self.condp(c) if va.s in ('TRUE', '1') else self.nott(c)
        if n['kind'] == 'BinaryOperator' and not (self.named(n) or self.fnmacro(n) or self.callmac(n)):
            o = n['opcode']
            l, r = n['inner']
            if o in ('&&', '||'):
                p = 30 if o == '&&' else 25
                f = lambda c, q: (lambda s, k: f'({s})' if k < q or k == 0 else s)(*self.condp(c))
                return f'{f(l, p)} {o} {f(r, p + 1)}', p
            if o in CMP:
                return self.compare(o, l, r), 35
        if n['kind'] == 'UnaryOperator' and n['opcode'] == '!':
            return self.nott(n['inner'][0])
        x = self.ex(n)
        return self.truth(x, True)

    def boolish(self, n):
        n = self.bare(n, True)
        return n['kind'] == 'BinaryOperator' and (n['opcode'] in CMP or n['opcode'] in ('&&', '||')) or n['kind'] == 'UnaryOperator' and n['opcode'] == '!'

    def truth(self, x, yes):
        if x.t == 'bool':
            return (x.s, x.p) if yes else ('!' + par(x, 90), 90)
        if x.lit is not None:
            return ('true' if bool(x.lit) == yes else 'false'), 100
        while x.base is not None and x.base.t in INT and x.t in INT and self.collapses(x.base.t, x.t, 'i64'):
            x = x.base
            if x.t == 'bool':
                return self.truth(x, yes)
        if self.is_ptr(x.t):
            return ('!' if yes else '') + par(x, 100) + '.is_null()', 90
        if self.is_fnptr(x.t):
            return par(x, 100) + ('.is_some()' if yes else '.is_none()'), 100
        z = '0.0' if x.t in FLT else '0'
        return f'{par(x, 36)} {"!=" if yes else "=="} {z}', 35

    def nott(self, n):
        """(text, precedence) of the negated truth value."""
        b = self.bare(n)
        if self.boolish(b) and not self.named(b):
            s, p = self.condp(b)
            return (s[1:], 90) if s.startswith('!') and p == 90 else (f'!({s})' if p < 90 else '!' + s, 90)
        return self.truth(self.ex(n), False)

    @staticmethod
    def fnas(x):
        k = re.fullmatch(r'Some\((\w+)\)', x.s)
        return X(f'Some({k.group(1)} as _)', 100, x.t) if k else x

    def compare(self, o, l, r):
        a, b = self.ex(l), self.ex(r)
        for x, y in ((a, b), (b, a)):
            if (y.t == 'null' or y.s in ('null()', 'null_mut()')) and o in ('==', '!='):
                if self.is_fnptr(x.t):
                    return par(x, 100) + ('.is_none()' if o == '==' else '.is_some()')
                return ('!' if o == '!=' else '') + par(x, 100) + '.is_null()'
        t = self.ct(l)
        a, b = self.fnas(a), self.fnas(b)
        if self.is_ptr(a.t) or self.is_ptr(b.t):
            if a.t != b.t:
                a, b = [X(par(x, 100) + '.cast_const()', 100, x.t) if x.t.startswith('*mut') else x for x in (a, b)]
        else:
            k = self.narrow(a, b)
            if k:
                a, b = k[0], k[1]
            else:
                a, b = self.conv(a, t), self.conv(b, t)
                if a.lit is not None and b.lit is not None:
                    a = X(f'{a.s}{self.canon(t)}', 100, a.t)
        s = par(a, 36)
        if o.startswith('<') and re.search(r'\bas [\w:]+$', s):
            s = f'({s})'
        return f'{s} {o} {par(b, 36)}'

    # ------------------------------------------------------------ statements
    def assign(self, n):
        l, r = n['inner']
        pre = ''
        rb = self.bare(r, True)
        if rb['kind'] == 'BinaryOperator' and rb['opcode'] == '=':
            pre = self.assign(rb) + ' '
            rb['_hoisted'] = True
        x = self.ex(l)
        v = self.conv(self.ex(r), self.ct(l))
        v = self.conv(v, x.t) if x.t in INT and v.t in INT else v
        if x.s.endswith('()') and self.bare(l)['kind'] == 'MemberExpr':
            return pre + re.sub(r'\.(\w+)\(\)$', lambda k: f'.set_{k.group(1)}({v.s});', x.s)
        return f'{pre}{x.s} = {self.short(v.s)};'

    def compound(self, n):
        o = n['opcode'][:-1]
        l, r = n['inner']
        x = self.ex(l)
        if self.is_ptr(x.t):
            return f'{x.s} = {self.at(x, self.ex(r), r, o == "-")};'
        ct = self.rt(n['computeResultType'].get('desugaredQualType', n['computeResultType']['qualType']))
        w = self.canon(ct)
        if o in '+-' and w in FLT and x.t == w:
            f = self.fuse(x, r, o == '-', w)
            if f:
                return f'{x.s} = {f.s};'
        y = self.ex(r)
        if o in ('<<', '>>') and x.t == w:
            return f'{x.s} {o}= {(y.base or y).s};'
        if x.t == w or o in '&|^' and x.t in INT and w in INT:
            return f'{x.s} {o}= {self.conv(y, x.t).s};'
        return f'{x.s} = {self.conv(self.arith(o, self.conv(x, ct), y, ct), x.t).s};'

    def effect(self, n):
        """An expression evaluated for its side effects."""
        n = self.bare(n)
        k = n['kind']
        m = self.callmac(n)
        if m:
            return [m.s + ';']
        if k in ('CStyleCastExpr', 'ImplicitCastExpr') and n['castKind'] == 'ToVoid':
            c = self.bare(n['inner'][0], True)
            if c['kind'] in ('DeclRefExpr', 'IntegerLiteral'):
                return [] if c['kind'] == 'IntegerLiteral' else [f'let _ = {self.ex(c).s};']
            return self.effect(n['inner'][0])
        if k == 'ConditionalOperator':
            c, a, b = n['inner']
            if '__assert_rtn' in json.dumps(a, default=str):
                q = self.bare(c, True)
                if q['kind'] == 'CallExpr':
                    q = self.bare(q['inner'][1], True)
                while q['kind'] == 'UnaryOperator' and q['opcode'] == '!':     # !(e), possibly doubled
                    q = self.bare(q['inner'][0], True)
                    break
                t = self.cond(q)
                return [f'debug_assert!({t});'] if 's_blast_check_best_evalue' not in t else []
            s = [f'if {self.cond(c)} {{', *self.effect(a), '}']
            e = self.effect(b)
            return s + (['else {', *e, '}'] if e else [])
        if k == 'BinaryOperator' and n['opcode'] == '=':
            return [self.assign(n)]
        if k == 'BinaryOperator' and n['opcode'] == ',':
            return self.effect(n['inner'][0]) + self.effect(n['inner'][1])
        if k == 'CompoundAssignOperator':
            return [self.compound(n)]
        if k == 'UnaryOperator' and n['opcode'] in ('++', '--'):
            x = self.ex(n['inner'][0])
            up = n['opcode'] == '++'
            if self.is_ptr(x.t):
                return [f'{x.s} = {par(x, 100)}.{"add" if up else "sub"}(1);']
            return [f'{x.s} {"+" if up else "-"}= 1;' if x.t not in FLT else f'{x.s} {"+" if up else "-"}= 1.0;']
        x = self.ex(n)
        return [f'{x.s};' if x.p > 0 else f'let _ = {x.s};']

    def first_assign(self, n):
        """The assignment evaluated first and unconditionally in n, if any."""
        n = self.bare(n, True)
        k = n['kind']
        if k == 'BinaryOperator':
            if n['opcode'] == '=':
                return None if n.get('_hoisted') else n
            return self.first_assign(n['inner'][0])
        if k == 'UnaryOperator' and n['opcode'] == '!':
            return self.first_assign(n['inner'][0])
        return None

    def comments_to(self, off):
        r = []
        while self.ci < len(self.comments) and self.comments[self.ci][0] < off:
            r += self.comments[self.ci][2].split('\n')
            self.ci += 1
        return r

    def trailing(self, end, out):
        if out and self.ci < len(self.comments):
            a, b, c = self.comments[self.ci]
            if a >= end and '\n' not in self.src[end:a] and re.fullmatch(r'[\s;,)}]*', self.src[end:a]):
                self.ci += 1
                if '\n' in c:
                    out[-1:-1] = c.split('\n') if not out[-1].startswith('}') else []
                    if out[-1].startswith('}'):
                        out += c.split('\n')
                else:
                    out[-1] += ' ' + c

    def stmt(self, n):
        k = n['kind']
        begin, end = n['b'][0][1], n['e'][0][1] + n['e'][0][2]
        first = min([begin] + [c[0] for c in self.comments[self.ci:self.ci + 1]])
        gap = re.search(r'\n[ \t\r]*\n[ \t\r]*(?:\n[ \t\r]*)*$', self.src[max(0, first - 200):first])
        out = ([''] if gap else []) + self.comments_to(begin)
        simple = k not in ('CompoundStmt', 'IfStmt', 'ForStmt', 'WhileStmt', 'DoStmt', 'SwitchStmt', 'LabelStmt')
        if simple:
            out += self.comments_to(end)
        f = getattr(self, 's_' + k, None)
        r = f(n) if f else self.effect(n)
        out += r
        self.trailing(end, out)
        return out

    def body(self, n):
        """Statement as the inside of a braced block."""
        if n['kind'] == 'CompoundStmt':
            out = self.block(n['inner'] if 'inner' in n else [])
            out += self.comments_to(n['e'][0][1])
            return out
        return self.stmt(n)

    def s_NullStmt(self, n):
        return []

    def s_CompoundStmt(self, n):
        return ['{', *self.body(n), '}']

    def refs(self, ns, ids):
        st = list(ns)
        while st:
            n = st.pop()
            if n.get('kind') == 'DeclRefExpr' and n['referencedDecl']['id'] in ids:
                return True
            st += [c for c in n.get('inner', []) if c]
        return False

    def gotos(self, ns):
        st, r = list(ns), set()
        while st:
            n = st.pop()
            if n.get('kind') == 'GotoStmt':
                r.add(n['targetLabelDeclId'])
            st += [c for c in n.get('inner', []) if c]
        return r

    def block(self, ns):
        """Statements; forward `goto label` becomes `break 'label` out of a block that ends at the label."""
        at = [i for i, n in enumerate(ns) if n['kind'] == 'LabelStmt']
        if at:
            i = at[-1]
            lab = ns[i]
            chain, rest = {lab['declId']}, lab['inner'][0]
            while rest['kind'] == 'LabelStmt':
                chain.add(rest['declId'])
                rest = rest['inner'][0]
            if chain & self.gotos(ns[:i]) and not chain & self.gotos(ns[i:]):
                k = 0
                while k < i and ns[k]['kind'] == 'DeclStmt':
                    k += 1
                out = self.block(ns[:k])
                for n in ns[k:i]:
                    if n['kind'] == 'DeclStmt':
                        for v in n['inner']:
                            if v['kind'] == 'VarDecl' and self.refs(ns[i:], {v['id']}):
                                out += self.decl(v, False)
                                v['_hoisted'] = True
                name = "'" + ident(lab['name']).replace('_label', '')
                self.ctx.append(['block', name, chain, False])
                inner = self.block(ns[k:i]) + self.comments_to(lab['b'][0][1])
                self.ctx.pop()
                return out + [f'{name}: {{', *inner, '}'] + self.block([rest] + ns[i + 1:])
        for i, n in enumerate(ns):
            if n['kind'] in ('ForStmt', 'WhileStmt') and n['inner'][-1]['kind'] == 'CompoundStmt':
                labs = [c['declId'] for c in n['inner'][-1].get('inner', []) if c['kind'] == 'LabelStmt']
                if labs and self.gotos(ns[:i]) & set(labs):
                    return self.enter_loop(ns, i, labs)
        out, i = [], 0
        while i < len(ns):
            n = ns[i]
            nm = self.exp_text(n['b']) if n['b'][2] else ''
            if nm in STM:
                at = n['b'][0][1]
                out += self.comments_to(at)
                while i < len(ns) and ns[i]['b'][2] and ns[i]['b'][0][1] == at:
                    i += 1
                arg = re.compile(r'\s*\(([^)]*)\)').match(self.src, at + len(nm)).group(1).strip()
                lab = ''
                if arg:
                    c = next(c for c in reversed(self.ctx) if c[0] == 'loop')
                    c[3] = True
                    lab = f'{arg}, {c[1]}, '
                out.append(f'{nm}!({lab}{STM[nm]});')
                continue
            out += self.stmt(n)
            i += 1
        return out

    def enter_loop(self, ns, i, labs):
        """C jumps to labels inside the unrolled loop ns[i]; Rust sets `entry` and skips the
        sections before that label in the first round."""
        n = ns[i]
        k = 0
        while k < i and ns[k]['kind'] == 'DeclStmt':
            k += 1
        out = self.block(ns[:k])
        for m in ns[k:i]:
            if m['kind'] == 'DeclStmt':
                for v in m['inner']:
                    if self.refs(ns[i:], {v['id']}):
                        out += self.decl(v, False)
                        v['_hoisted'] = True
        self.ctx.append(['enter', "'enter", {d: j + 1 for j, d in enumerate(labs)}, False])
        inner = self.block(ns[k:i])
        cond, inc = (n['inner'][2], n['inner'][3]) if n['kind'] == 'ForStmt' else (n['inner'][-2], None)
        if n['kind'] == 'ForStmt' and n['inner'][0]:
            inner += self.effect(n['inner'][0])
        self.ctx.pop()
        out += ['/* C jumps into the unrolled loop; `entry` is the label to start from */', 'let mut entry: i32 = 0;', "'enter: {", *inner, '}']
        self.nl += 1
        step = self.effect(inc) if inc else []
        c = ['loop', f"'l{self.nl}", ['entry = 0;', *step], False]
        self.ctx.append(c)
        secs = [[]]
        for m in n['inner'][-1]['inner']:
            if m['kind'] == 'LabelStmt':
                secs.append([m['inner'][0]])
            else:
                secs[-1].append(m)
        body = []
        for j, sec in enumerate(secs):
            code = self.block(sec)
            body += [f'if entry <= {j} {{', *code, '}'] if j < len(secs) - 1 else code
        body += self.comments_to(n['inner'][-1]['e'][0][1])
        self.ctx.pop()
        out += [(c[1] + ': ' if c[3] else '') + 'loop {', f'if entry == 0 && !({self.cond(cond)}) {{', 'break;', '}', *body, 'entry = 0;', *step, '}']
        return out + self.block(ns[i + 1:])

    def s_LabelStmt(self, n):
        return [f'MANUAL!("label {n["name"]}");', *self.stmt(n['inner'][0])]

    def s_GotoStmt(self, n):
        for c in reversed(self.ctx):
            if c[0] == 'enter' and n['targetLabelDeclId'] in c[2]:
                return [f'entry = {c[2][n["targetLabelDeclId"]]};', f'break {c[1]};']
            if c[0] == 'block' and c[2] != 'next' and n['targetLabelDeclId'] in c[2]:
                return [f'break {c[1]};']
        return [f'MANUAL!("goto {self.labels.get(n["targetLabelDeclId"])}");']

    def decl(self, v, init=True):
        if v['kind'] in ('RecordDecl', 'TypedefDecl'):
            return []
        if v['kind'] != 'VarDecl':
            return [f'MANUAL!("local {v["kind"]}");']
        nm = ident(v['name'])
        taken = {x for i, x in self.names.items() if i != v['id'] and self.orig[i] != v['name']}
        while nm in taken:
            nm += '_'
        self.names[v['id']], self.orig[v['id']] = nm, v['name']
        q = v['type']['qualType']
        try:
            ty = g.parse_type(q)
        except Exception:
            ty = g.parse_type(v['type'].get('desugaredQualType', q))
        if ty.k == 'arr':
            f, o, l = v['loc'][0]
            ty = self.e.dims(ty, text(rel(f)), o + l, self.mod)
            t = self.e.rs(ty, self.mod)
        else:
            t = self.rt(q)
        self.vtypes[v['id']] = t
        val = None
        i = [c for c in v.get('inner', []) if not c['kind'].endswith('Attr') and not c['kind'].endswith('Comment')]
        pre = []
        if 'init' in v and init and i:
            a = self.bare(i[-1], True)
            if a['kind'] == 'BinaryOperator' and a['opcode'] == '=':
                pre = [self.assign(a)]
                a['_hoisted'] = True
            val = self.short(self.conv(self.ex(i[-1]), t).s)
        if v.get('storageClass') == 'static':
            const = 'const' in q.split('*')[-1] if '*' in q else 'const' in q
            mut = '' if const or v['id'] not in self.modified else 'mut '
            if not mut:
                self.ro.add(v['id'])
            return [f'static {mut}{nm}: {t} = {val or self.zeroed(t)};']
        if v.pop('_hoisted', None):
            return pre + ([f'{nm} = {val};'] if val else [])
        if val is None and (ty.k == 'arr' or self.canon(t) in self.recs):
            val = self.zeroed(t)
        mut = 'mut ' if val is None or v['id'] in self.modified else ''
        return pre + [f'let {mut}{nm}: {t}' + (f' = {val}' if val is not None else '') + ';']

    def s_DeclStmt(self, n):
        return [l for v in n['inner'] for l in self.decl(v)]

    def s_ReturnStmt(self, n):
        if not n.get('inner'):
            return ['return;']
        c = n['inner'][0]
        a = self.first_assign(c)
        pre = []
        if a:
            pre = [self.assign(a)]
            a['_hoisted'] = True
        return pre + [f'return {self.short(self.conv(self.ex(c), self.ret).s)};']

    def s_IfStmt(self, n):
        c, a = n['inner'][:2]
        pre = []
        while True:
            h = self.first_assign(c)
            if not h:
                break
            pre.append(self.assign(h))
            h['_hoisted'] = True
        out = pre + [f'if {self.cond(c)} {{']
        out += self.comments_to(a['b'][0][1])
        out += self.body(a) + ['}']
        if len(n['inner']) > 2:
            b = n['inner'][2]
            cs = self.comments_to(b['b'][0][1])
            if b['kind'] == 'IfStmt' and not self.first_assign(b['inner'][0]) and not cs:
                r = self.s_IfStmt(b)
                r[0] = 'else ' + r[0]
                out += r
            else:
                out += ['else {', *cs, *self.body(b), '}']
        return out

    def has(self, n, kind, stop):
        for c in n.get('inner', []):
            if c and (c['kind'] == kind or c['kind'] not in stop and self.has(c, kind, stop)):
                return True
        return False

    def loop(self, head, body, tail, inc=None, label_continue=False):
        self.nl += 1
        c = ['loop', f"'l{self.nl}", inc, False]
        self.ctx.append(c)
        if label_continue:
            self.ctx.append(['block', f"'next{self.nl}", 'next', False])
        b = self.body(body)
        if label_continue:
            self.ctx.pop()
            b = [f"'next{self.nl}: {{", *b, '}']
        self.ctx.pop()
        return [(c[1] + ': ' if c[3] else '') + head + ' {', *b, *tail, '}']

    def while_cond(self, c):
        pre = []
        while True:
            h = self.first_assign(c)
            if not h:
                break
            pre.append(self.assign(h))
            h['_hoisted'] = True
        s = self.cond(c)
        if pre:
            return 'while { ' + ' '.join(pre) + ' ' + s + ' }'
        return 'loop' if s == 'true' else 'while ' + s

    def s_ForStmt(self, n):
        i, _, c, inc, b = n['inner']
        out, scoped = [], False
        if i:
            if i['kind'] == 'DeclStmt':
                scoped = True
                out += self.s_DeclStmt(i)
            else:
                out += self.effect(i)
        head = self.while_cond(c) if c else 'loop'
        step = self.effect(inc) if inc else []
        out += self.loop(head, b, step, step)
        return ['{', *out, '}'] if scoped else out

    def s_WhileStmt(self, n):
        c, b = n['inner'][-2:]
        return self.loop(self.while_cond(c), b, [], [])

    def s_DoStmt(self, n):
        b, c = n['inner']
        s = self.cond(c)
        stop = ('ForStmt', 'WhileStmt', 'DoStmt')
        if s == 'false' and not self.has(b, 'BreakStmt', stop) and not self.has(b, 'ContinueStmt', stop):
            return ['{', *self.body(b), '}']
        return self.loop('loop', b, [f'if !({s}) {{', 'break;', '}'], [], self.has(b, 'ContinueStmt', stop))

    def s_BreakStmt(self, n):
        inner = False
        for c in reversed(self.ctx):
            if c[0] == 'loop':
                if inner:
                    c[3] = True
                    return [f'break {c[1]};']
                return ['break;']
            if c[0] == 'switch':
                c[3] = True
                return [f'break {c[1]};']
            inner = True
        return ['MANUAL!("break");']

    def s_ContinueStmt(self, n):
        inner = False
        for c in reversed(self.ctx):
            if c[0] == 'block' and c[2] == 'next':
                return [f'break {c[1]};']
            if c[0] == 'loop':
                if inner:
                    c[3] = True
                return [*(c[2] or []), f'continue {c[1]};' if inner else 'continue;']
            inner = True
        return ['MANUAL!("continue");']

    def s_SwitchStmt(self, n):
        c, b = n['inner'][-2:]
        groups = []
        for s in b.get('inner', []):
            while s['kind'] in ('CaseStmt', 'DefaultStmt'):
                if not groups or groups[-1][1]:
                    groups.append([[], []])
                groups[-1][0].append(s['inner'][0] if s['kind'] == 'CaseStmt' else None)
                s = s['inner'][-1]
            groups[-1][1].append(s)
        self.nl += 1
        ctx = ['switch', f"'sw{self.nl}", None, False]

        def ends(ss):
            ss = [s for s in ss if s['kind'] != 'NullStmt']
            if not ss:
                return False
            l = ss[-1]
            if l['kind'] == 'CompoundStmt':
                return ends(l.get('inner', []))
            if l['kind'] == 'IfStmt' and len(l['inner']) == 3:
                return ends([l['inner'][1]]) and ends([l['inner'][2]])
            return l['kind'] in ('BreakStmt', 'ReturnStmt', 'ContinueStmt', 'GotoStmt') or 'abort' in json.dumps(l.get('inner', [{}])[0].get('inner', [{}])[0] if l.get('inner') else {}, default=str)
        fall = any(not ends(gr[1]) for gr in groups[:-1])
        x = self.ex(c)
        while x.base is not None and x.base.t in INT and x.t in INT and self.collapses(x.base.t, x.t, 'i64'):
            x = x.base
        pats, want = [], set()
        for labs, _ in groups:
            ps = []
            for l in labs:
                if l is None:
                    ps.append('_')
                    continue
                y = self.ex(l)
                while y.base is not None:
                    y = y.base
                ps.append(y.s)
                if y.lit is None:
                    want.add(y.t)
            pats.append('_' if '_' in ps else ' | '.join(ps))
        if len(want) == 1:
            x = self.conv(x, next(iter(want)))
        self.ctx.append(ctx)
        arms = []
        for (labs, ss) in groups:
            out = []
            for s in ss:
                if s['kind'] == 'BreakStmt' and s is ss[-1]:
                    out += self.comments_to(s['b'][0][1])
                elif s is ss[-1] and s['kind'] == 'CompoundStmt' and s.get('inner') and s['inner'][-1]['kind'] == 'BreakStmt':
                    out += self.comments_to(s['b'][0][1]) + ['{', *self.block(s['inner'][:-1]), *self.comments_to(s['e'][0][1]), '}']
                else:
                    out += self.stmt(s)
            arms.append(out)
        self.ctx.pop()
        if fall:
            ctx[3] = True
            r = ['/* C cases fall through: enter at `case` and run on until a break */', f'let case: i32 = match {x.s} {{']
            for i, p in sorted(enumerate(pats), key=lambda q: q[1] == '_'):
                r.append(f'{p} => {i},')
            if '_' not in pats:
                r.append(f'_ => {len(pats)},')
            r.append('};')
            for i, (gr, a) in enumerate(zip(groups, arms)):
                last = gr[1][-1] if gr[1] else None
                brk = last is not None and (last['kind'] == 'BreakStmt' or last['kind'] == 'CompoundStmt' and last.get('inner') and last['inner'][-1]['kind'] == 'BreakStmt')
                if i == len(groups) - 1 and '_' in pats:
                    r += a
                else:
                    r += [f'if case <= {i} {{', *a, *([f'break {ctx[1]};'] if brk and i < len(groups) - 1 else []), '}']
        else:
            r = [f'match {x.s} {{']
            for p, a in sorted(zip(pats, arms), key=lambda q: q[0] == '_'):
                r += [f'{p} => {{', *a, '}']
            if '_' not in pats:
                r.append('_ => {}')
            r.append('}')
        return [f'{ctx[1]}: {{', *r, '}'] if ctx[3] else r

    # ------------------------------------------------------------ functions
    def function(self, mod, name, fn):
        self.mod = mod
        self.uses = set()
        self.e.uses[mod] = set()
        self.names, self.orig, self.vtypes, self.labels = {}, {}, {}, {}
        self.ro, self.modified, self.ctx, self.nl, self.fused, self.active = set(), set(), [], 0, 0, set()
        self.recs = {n for _, n in self.m.records}
        x = self.m.functions[(mod, name)]
        self.src = text(x['file'])
        body = next(c for c in fn['inner'] if c['kind'] == 'CompoundStmt')
        a, z = body['b'][0][1], body['e'][0][1]
        self.comments = []
        for k in re.finditer(r'"(?:[^"\\\n]|\\.)*"|\'(?:[^\'\\\n]|\\.)+\'|/\*.*?\*/|//[^\n]*', self.src[a:z], re.S):
            if k.group()[0] == '/':
                c = k.group().replace('\r', '')
                c = c[:2] + re.sub(r'^[*!]+(?!/)', '', c[2:]).replace('/*', '/ *') if c.startswith('/*') else re.sub(r'^//[/!]', '// ', c)
                c = '\n'.join(l.strip() if i else l.rstrip() for i, l in enumerate(c.encode('latin-1').decode('utf-8', 'replace').split('\n')))
                self.comments.append((a + k.start(), a + k.end(), c))
        self.ci = 0

        def scan(n, mut=False):
            k = n.get('kind')
            if k == 'LabelStmt':
                self.labels[n['declId']] = n['name']
            tgt = None
            if k == 'BinaryOperator' and n['opcode'] == '=' or k == 'CompoundAssignOperator' or k == 'UnaryOperator' and n['opcode'] in ('++', '--', '&'):
                tgt = n['inner'][0]
            if k == 'ImplicitCastExpr' and n.get('castKind') == 'ArrayToPointerDecay':
                tgt = n['inner'][0]
            while tgt:
                tgt = self.bare(tgt, True)
                if tgt['kind'] == 'DeclRefExpr':
                    self.modified.add(tgt['referencedDecl']['id'])
                    break
                if tgt['kind'] == 'MemberExpr' and not tgt.get('isArrow') or tgt['kind'] == 'ArraySubscriptExpr' and self.bare(tgt['inner'][0]).get('castKind') == 'ArrayToPointerDecay':
                    tgt = tgt['inner'][0]
                else:
                    break
            for c in n.get('inner', []):
                if c:
                    scan(c)
        scan(body)
        ps = []
        params = [c for c in fn['inner'] if c['kind'] == 'ParmVarDecl']
        for c, (pn, pt) in zip(params, x['params']):
            t = self.e.rs(g.parse_type(pt), mod)
            nm = ident(pn) if pn else '_'
            self.names[c['id']], self.orig[c['id']], self.vtypes[c['id']] = nm, pn, t
            ps.append(('mut ' if c['id'] in self.modified else '') + f'{nm}: {t}')
        ret = x['type'].split('(')[0].strip()
        self.ret = '' if ret == 'void' else self.e.rs(g.parse_type(ret), mod)
        out = self.block(body.get('inner', [])) + self.comments_to(z)
        if len(out) and re.match(r'return\b(.*);$', out[-1]) and '\n' not in out[-1]:
            v = out[-1][6:-1].strip()
            out[-1] = v if v else ''
        s = f'pub unsafe extern "C" fn {ident(name)}({", ".join(ps)}){" -> " + self.ret if self.ret else ""} {{\n' + '\n'.join(out) + '\n}\n'
        inline = '#[inline]\n' if re.search(r'NCBI_INLINE|\binline\b|NCBI_FORCEINLINE', self.src[max(0, x['off'] - 120):x['off']].split('}')[-1]) else ''
        uses = set(self.uses) | {('core::ffi' if p == ('core', 'ffi') else 'crate::' + '::'.join(p), n) for p, n in self.e.uses[mod]}
        return inline + s, uses, self.fused


def rustfmt(s):
    r = subprocess.run(['rustfmt', '--edition', '2024', '--config', 'max_width=110,use_small_heuristics=Max'], input=s, capture_output=True, text=True)
    return (r.stdout, '') if r.returncode == 0 else (s, r.stderr[:600])


def add_uses(path, uses):
    s = open(path, encoding='utf-8').read()
    have = collections.defaultdict(set)
    for k in re.finditer(r'(?m)^use ([\w:]+)::(?:\{([^}]*)\}|(\w+));\n', s):
        have[k.group(1)] |= {x.strip() for x in (k.group(2) or k.group(3)).split(',') if x.strip()}
    for p, n in uses:
        have[p].add(n)
    s = re.sub(r'(?m)^use ([\w:]+)::(?:\{([^}]*)\}|(\w+));\n', '', s)
    code = re.sub(r'//[^\n]*|/\*.*?\*/', ' ', s, flags=re.S)
    lines = []
    order = lambda p: (not p.startswith('core'), not p.startswith('libc'), p)
    for p in sorted(have, key=order):
        ns = sorted(n for n in have[p] if re.search(rf'\b{n}\b', code))
        if ns:
            lines.append(f'use {p}::' + (ns[0] if len(ns) == 1 else '{' + ', '.join(ns) + '}') + ';\n')
    k = s.index('\n\n') + 2
    s = s[:k] + ''.join(lines) + ('' if s[k:].startswith('\n') else '\n') + s[k:]
    open(path, 'w', encoding='utf-8').write(s)


def main():
    d = Draft()
    os.makedirs(f'{CACHE}/frag', exist_ok=True)
    by = {}
    with ProcessPoolExecutor(5) as pool:
        for fns in pool.map(trees, translation_units()):
            for k, v in fns.items():
                by.setdefault((module_of(k[0]), k[1]), v)
    every = '--all' in sys.argv
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    if every:
        mods = sorted({md for md, _ in d.m.functions})
    else:
        mods = [md for md in {md for md, _ in d.m.functions} if md[-1] == args[0]]
    stat = collections.Counter()
    for md in mods:
        frag, uses = '', set()
        fs = sorted((x['file'].startswith('src'), x['off'], n) for (m2, n), x in d.m.functions.items() if m2 == md)
        for _, _, n in fs:
            if every and (md, ident(n)) in d.have or args[1:] and n not in args[1:]:
                continue
            try:
                s, u, _ = d.function(md, n, by[(md, n)])
            except Exception as ex:
                if '--trace' in sys.argv:
                    raise
                stat['failed'] += 1
                print(f'FAILED {md[-1]} {n}: {type(ex).__name__} {ex}', file=sys.stderr)
                continue
            s, err = rustfmt(s)
            stat['unformatted'] += bool(err)
            if err:
                print(f'rustfmt {md[-1]} {n}: {err}', file=sys.stderr)
            stat['drafted'] += 1
            stat['manual spots'] += s.count('MANUAL!')
            for q in re.findall(r'MANUAL!\("(.*?)"', s):
                print(f'MANUAL {md[-1]} {n}: {q}', file=sys.stderr)
            frag += s + '\n'
            uses |= u
        if every and frag:
            p = f'{CACHE}/frag/{md[-1]}.rs'
            open(p, 'w').write(frag)
            subprocess.run([sys.executable, f'{ROOT}/tools/insert_fns.py', md[-1]], stdin=open(p), stdout=subprocess.DEVNULL, check=True)
            add_uses(f'{ROOT}/src/' + '/'.join(md) + '.rs', uses)
        elif frag:
            print(''.join(f'// use {a}::{b}\n' for a, b in sorted(uses)) + frag)
    print(dict(stat), file=sys.stderr)


if __name__ == '__main__':
    main()
