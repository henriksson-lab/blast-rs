"""Writes tests/common/calls.rs: `k!(side, rust_name(args))` calls that function of the port
or the original it was translated from."""
import csv, glob, re
src = {f: open(f, encoding='utf-8').read() for f in sorted(glob.glob('src/**/*.rs', recursive=True) + glob.glob('ncbi-toolkit/src/**/*.rs', recursive=True))}
syms = set(re.findall(r'oracle_\w+', open('oracle/src/generated.rs').read()))
where = {}
for f, s in src.items():
    for k in re.finditer(r'(?m)^pub unsafe extern "C" fn (\w+)\(', s):
        i, d, n, last = k.end(), 0, 0, False
        while d >= 0:                                      # count the parameters
            c = s[i]
            d += (c in '([{<') - (c in ')]}' or c == '>' and s[i - 1] != '-')
            if c == ',' and d == 0:
                n += 1; last = False
            elif not c.isspace() and d >= 0:
                last = True
            i += 1
        where[k.group(1)] = (re.sub('^src/', 'blast_rs/', re.sub('^ncbi-toolkit/src/', 'ncbi_toolkit/', f))[:-3].replace('/', '::'), n + last)
o = ['//! Written by tools/gen_calls.py.', '#[macro_export]', 'macro_rules! k {']
missing = []
for r in csv.DictReader(open('port/manifest.csv')):
    n = r['rust_name']
    m = r['c_file'].split('/')[-1].rsplit('.', 1)[0]
    sym = f'oracle_{m}__{r["c_name"]}'
    if n not in where or sym not in syms:
        missing.append((n, sym)); continue
    mod, args = where[n]
    o.append(f'    ($s:expr, {n}($($a:expr),* $(,)?)) => {{ $crate::calls_fn!($s, {mod}::{n}, {sym}, ({", ".join("_" * args)}))($($a),*) }};')
o += ['}', '''#[macro_export]
macro_rules! calls_fn {
    ($side:expr, $($p:ident)::+, $sym:ident, ($($a:tt),*)) => {{
        let r: unsafe extern "C" fn($($a),*) -> _ = $($p)::+;
        if $side == $crate::common::search::Side::C {
            #[allow(unused_unsafe)]
            unsafe { $crate::common::search::same_type(r, blast_oracle::generated::$sym as *const std::ffi::c_void) }
        } else { r }
    }};
}''']
open('tests/common/calls.rs', 'w').write('\n'.join(o) + '\n')
print(len(o), 'arms; missing', missing)
