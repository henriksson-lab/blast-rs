"""Writes ncbi-toolkit/src/objects/*/*_.rs: the ASN.1 types BLAST uses, from NCBI's own specifications.

NCBI's datatool turns src/objects/X/X.asn, with C++ types from X.def, into classes. This does the
same into calls of the ASN_* macros in ncbi-toolkit/src/serial/macros.rs, which make the types and their readers
and writers. Hand-written methods live beside them (Seq_id.cpp -> seq_id.rs), as in the original.
"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cmodel import ident, ROOT
SRC = f'{ROOT}/reference/src/ncbi-blast-2.17.0+-src/c++/src/objects'
MODULES = ['general', 'biblio', 'medline', 'pub', 'seqloc', 'seqcode', 'seqfeat', 'seqblock', 'seqres', 'seqtable', 'seqalign',
           'seq', 'seqset', 'blastdb', 'scoremat', 'blast', 'blastxml', 'seqsplit', 'id1', 'id2']
# Specifications in a C++ namespace of their own, whose names occur elsewhere too.
NAMESPACES = ['blastxml2']
CXX = {'TSeqPos': 'TSeqPos', 'TSignedSeqPos': 'TSignedSeqPos', 'ncbi::TGi': 'TGi', 'ncbi::TTaxId': 'TTaxId', 'ncbi::TIntId': 'TIntId',
       'ncbi::TEntrezId': 'TEntrezId', 'Int8': 'i64', 'Uint8': 'u64', 'Int4': 'i32', 'Uint4': 'u32', 'Int2': 'i16', 'Int1': 'i8', 'char': 'i8', 'signed char': 'i8',
       'unsigned char': 'u8', 'int': 'i32', 'unsigned': 'u32', 'double': 'f64', 'bool': 'bool'}
TOK = re.compile(r'\s+|--(?:(?!--)[^\n])*(?:--|(?=\n)|$)|(::=|"(?:[^"]|"")*"|[A-Za-z][A-Za-z0-9-]*[A-Za-z0-9]|[A-Za-z]|-?\d+(?:\.\d+)?|\.\.\.|[{}(),;|])')


def tokens(path):
    s, i, out = open(path, encoding='latin-1').read(), 0, []
    while i < len(s):
        k = TOK.match(s, i)
        assert k, (path, s[i:i + 60])
        i = k.end()
        if k.group(1):
            out.append(k.group(1))
    return out


class Parser:
    def __init__(self, path):
        self.t, self.i = tokens(path), 0

    def peek(self): return self.t[self.i] if self.i < len(self.t) else None

    def next(self, want=None):
        x = self.t[self.i]
        assert want in (None, x), f'{want} expected, got {self.t[self.i-5:self.i+5]}'
        self.i += 1
        return x

    def modules(self):
        while self.peek():
            name = self.next()
            self.next('DEFINITIONS'); self.next('::='); self.next('BEGIN')
            while self.peek() in ('EXPORTS', 'IMPORTS'):
                while self.next() != ';': pass
            while self.peek() != 'END':
                n = self.next()
                self.next('::=')
                yield name, n, self.type()
            self.next('END')

    def type(self):
        w = self.next()
        if w in ('SEQUENCE', 'SET'):
            if self.peek() == 'OF':
                self.next()
                return (w + ' OF', self.type())
            return (w, self.members(True))
        if w == 'CHOICE':
            return (w, self.members(False))
        if w == 'ENUMERATED' or (w == 'INTEGER' and self.peek() == '{'):
            self.next('{')
            v = []
            while True:
                n = self.next(); self.next('('); v.append((n, int(self.next()))); self.next(')')
                if self.next() == '}': return ('ENUM', w == 'INTEGER', v)
        if w == 'OCTET': self.next('STRING'); return ('OCTETS',)
        if w == 'BIT': self.next('STRING'); return ('BITS',)
        if w in ('VisibleString', 'UTF8String', 'StringStore', 'INTEGER', 'BOOLEAN', 'REAL', 'NULL', 'BigInt'): return (w,)
        assert w[0].isupper(), w
        return ('REF', w)

    def members(self, seq):
        self.next('{')
        out = []
        while True:
            n, t, p, d = self.next(), self.type(), 'req', None
            if seq and self.peek() == 'OPTIONAL': self.next(); p = 'opt'
            elif seq and self.peek() == 'DEFAULT': self.next(); p, d = 'def', self.next()
            out.append((n, t, p, d))
            if self.next() == '}': return out


def read_def(path):
    d, sec = {}, ''
    for l in open(path, encoding='latin-1') if os.path.exists(path) else []:
        l = l.split(';')[0].strip()
        if l.startswith('['): sec = l.strip('[] ')
        elif '=' in l:
            k, v = [x.strip() for x in l.split('=', 1)]
            d[sec, k] = v
    return d


def cid(n): return n.replace('-', '_')


types, order, defs, module = {}, [], {}, {}


def load(m):
    defs[m] = read_def(f'{SRC}/{m}/{m}.def')
    for mod, n, t in Parser(f'{SRC}/{m}/{m}.asn').modules():
        assert n not in types, n
        types[n] = (m, t)
        module[n] = mod
        order.append(n)


for m in MODULES: load(m)


def refs(t, inline=True):
    """Types stored directly inside t, without a Vec between."""
    if t[0] == 'REF': return {t[1]}
    if t[0] in ('SEQUENCE', 'SET', 'CHOICE'): return set().union(*(refs(x[1]) for x in t[1]))
    return set()


def reaches(a, b, seen):
    for r in refs(types[a][1]) if a in types else ():
        if r == b: return True
        if r not in seen:
            seen.add(r)
            if reaches(r, b, seen): return True
    return False


class Emit:
    def __init__(self, m): self.m, self.out, self.nested = m, [], set()

    def cxx(self, top, path):
        k = '.'.join(path + ['_type'])
        d = defs[self.m]
        # datatool doesn't mind the case of the names of sections (seqsplit.def)
        return d.get((top, k)) or next((v for (sec, x), v in d.items() if x == k and sec.lower() == top.lower()), None)

    @staticmethod
    def element_types(t):
        return sum(m[1][0].endswith(' OF') and m[1][1][0] in ('SEQUENCE', 'SET', 'CHOICE') for m in t[1]) if t else 0

    def value(self, top, owner, path, t):
        """(Rust type, codec) of a member; nested types are written out first, named as datatool does."""
        k = t[0]
        if k == 'REF':
            if types[t[1]][1][0] == 'ENUM': return f'E{cid(t[1])}', f'EnumOf<{cid(t[1])}_values>'
            n = f'C{cid(t[1])}'
            if (top, t[1]) in SHARED: return f'std::sync::Arc<{n}>', 'Shared<Obj>'
            return (f'Box<{n}>', 'Boxed<Obj>') if t[1] == top or (top, t[1]) in BOXED or reaches(t[1], top, set()) else (n, 'Obj')
        if k in ('SEQUENCE OF', 'SET OF'):
            ty, c = self.value(top, owner, path + ['E'], t[1])
            if ty.startswith('Box<'): ty, c = ty[4:-1], 'Obj'
            if (self.cxx(top, path) or defs[self.m].get((f'NCBI-Blast4.{top}', '_type'))) == 'set':
                return f'std::collections::BTreeSet<{ty}>', f'SetOf<{c}>'   # the streams take the tag from the C++ container
            return f'Vec<{ty}>', f'{"SeqOf" if k[2] == "Q" else "SetOf"}<{c}>'
        if k in ('INTEGER', 'BigInt'):
            x = self.cxx(top, path)
            assert x is None or x in CXX, x
            return (CXX[x] if x else 'i64' if k == 'BigInt' else 'i32'), 'Int'
        simple = {'VisibleString': ('string', 'Visible'), 'UTF8String': ('string', 'Utf8'), 'StringStore': ('string', 'Store'), 'BOOLEAN': ('bool', 'Bool'),
                  'REAL': ('f64', 'Real'), 'NULL': ('()', 'Null'), 'OCTETS': ('Vec<u8>', 'Octets'), 'BITS': ('Vec<bool>', 'Bits')}
        if k in simple: return simple[k]
        part = cid(path[-1]) if path else ''
        part = part[:1].upper() + part[1:]
        if k == 'ENUM':
            n = f'{owner}_E{part}'
            self.enum(n, f'{owner}_{part}_values', '', t, f'e{part}_', owner)
            return n, f'EnumOf<{owner}_{part}_values>'
        n = f'{owner}_C_{part}'
        if part == 'E' and self.element_types(types[top][1] if len(path) == 2 else None) > 1:
            m = cid(path[-2])   # several containers of nested types in one class: named after their members
            n += f'_{m[:1].upper()}{m[1:]}'
        assert n not in self.nested, n
        self.nested.add(n)
        self.compound(top, n, '', path, t)
        return n, 'Obj'

    def enum(self, n, vals, asn, t, prefix, owner):
        o = f' in {owner}' if owner else ''
        self.out.append(f'ASN_ENUM! {{\n    {n}, {vals}, "{asn}", {str(t[1]).lower()}{o} {{\n' +
                        ''.join(f'        {prefix}{cid(a)} = {v} "{a}",\n' for a, v in t[2]) + '    }\n}\n')

    def default(self, d, v, t):
        if d.startswith('"'): return f'b{d}.to_vec()'
        if d in ('TRUE', 'FALSE'): return d.lower()
        if re.match(r'-?\d', d): return d
        e = t if t[0] == 'ENUM' else types[t[1]][1]
        return str(dict(e[2])[d])

    def compound(self, top, n, asn, path, t):
        name = f'"{asn}" of "{module[asn]}"' if asn else '""'
        if t[0] not in ('SEQUENCE', 'SET', 'CHOICE'):
            v = self.value(top, n, path, t)
            check = ', "empty Seq-descr is not allowed"' if n == 'CSeq_descr' else ''   # Seq_descr.cpp: PostRead, PreWrite
            self.out.append(f'ASN_ALIAS! {{ {n}, {name}, {v[0]} => {v[1]}{check} }}\n')
            return
        rows = []
        for a, mt, p, d in t[1]:
            v = self.value(top, n, path + [a], mt)
            if t[0] == 'CHOICE':
                rows.append(f'        e_{cid(a)[:1].upper() + cid(a)[1:]} "{a}": {v[0]} => {v[1]},\n')
            else:
                f = ident(cid(a))
                q = f'[def(get_{f.replace("r#", "")} {self.default(d, v, mt)})]' if p == 'def' else f'[{p}]'
                rows.append(f'        {q} {f} "{a}": {v[0]} => {v[1]},\n')
        if t[0] == 'CHOICE': self.out.append(f'ASN_CHOICE! {{\n    {n}, {n}_E_Choice, {name} {{\n{"".join(rows)}    }}\n}}\n')
        else:
            rows += EXTRA.get(n, [])
            self.out.append(f'ASN_CLASS! {{\n    {n}, {name}, {str(t[0] == "SET").lower()} {{\n{"".join(rows)}    }}\n}}\n')


# All members are CRefs in the original. Here most are values; these are shared, as they are passed on in large numbers,
# or boxed, as they are much larger than the usual choices of the same type.
SHARED = {('Seq-align-set', 'Seq-align'), ('Seq-align', 'Std-seg'), ('Seq-align', 'Dense-diag')}
BOXED = {('Seq-align', 'Packed-seg'), ('Seq-align', 'Spliced-seg'), ('Seq-align', 'Sparse-seg'),
         ('Seq-loc', 'Seq-point'), ('Seq-loc', 'Packed-seqpnt'), ('Seq-loc', 'Seq-bond'), ('Seq-loc', 'Feat-id')}
# Members that the hand-written part of a class adds; they aren't in the specification.
EXTRA = {'CDense_seg': ['        + widths: Option<Vec<i32>>,\n']}

names = []
for m in MODULES + NAMESPACES:
    if m in NAMESPACES:
        types.clear(); order.clear(); module.clear()
        load(m)
    e = Emit(m)
    for n in order:
        if types[n][0] == m:
            t = types[n][1]
            if t[0] == 'ENUM': e.enum(f'E{cid(n)}', f'{cid(n)}_values', n, t, f'e{cid(n)}_', None)
            else: e.compound(n, f'C{cid(n)}', n, [], t)
    head = f'//! Generated by tools/gen_asn.py from objects/{m}/{m}.asn. Do not edit.\n#![allow(unused_imports)]\n#![cfg_attr(rustfmt, rustfmt::skip)]\n' \
           'use crate::objects::*;\nuse crate::serial::*;\nuse crate::{ASN_ALIAS, ASN_CHOICE, ASN_CLASS, ASN_ENUM};\n\n'
    os.makedirs(f'{ROOT}/ncbi-toolkit/src/objects/{m}', exist_ok=True)
    open(f'{ROOT}/ncbi-toolkit/src/objects/{m}/{m}_.rs', 'w').write(head + '\n'.join(e.out))
    names.append((m, len(e.out)))
raw = {'pub': 'r#pub'}
mods = ''.join(f'pub mod {raw.get(m, m)};\n' for m, _ in names)
uses = ''.join(f'pub use {raw.get(m, m)}::*;\n' for m, _ in names if m not in NAMESPACES)
open(f'{ROOT}/ncbi-toolkit/src/objects/mod.rs', 'w').write('//! NCBI data model types. The list is written by tools/gen_asn.py.\n' + mods + '\n' + uses + '''
/// Sequence positions and lengths.
pub type TSeqPos = u32;
pub type TSignedSeqPos = i32;
/// `Int8`, as in builds with NCBI_INT8_GI.
pub type TIntId = i64;
pub type TGi = TIntId;
pub const ZERO_GI: TGi = 0;
pub const INVALID_TAX_ID: TTaxId = -1;
pub type TEntrezId = TIntId;
pub type TTaxId = i32;
''')
for m, _ in names:
    if not os.path.exists(f'{ROOT}/ncbi-toolkit/src/objects/{m}/mod.rs'):
        open(f'{ROOT}/ncbi-toolkit/src/objects/{m}/mod.rs', 'w').write(f'pub mod {m}_;\n\npub use {m}_::*;\n')
print(names)
