"""Rewrites the spots where a debug test run reports overflow in unsigned arithmetic,
which wraps by definition in C, to wrapping_add/sub/mul.
Usage: fix_wraps.py <logs>. Signed overflow is undefined in C, so those are only reported."""
import re, sys

seen = set()
for f in sys.argv[1:]:
    t = open(f, errors='replace').read()
    for k in re.finditer(r'panicked at (src/\S+\.rs):(\d+):(\d+):\nattempt to (add|subtract|multiply) with overflow', t):
        seen.add((k.group(1), int(k.group(2)), int(k.group(3)), k.group(4)))
OP = {'add': ('+', 'wrapping_add'), 'subtract': ('-', 'wrapping_sub'), 'multiply': ('*', 'wrapping_mul')}


def operand(s, i):
    """End of a unary/postfix expression with `as` casts starting at i."""
    while s[i] in ' \n*-!&':
        i += 1
    while True:
        if s[i] in '([':
            d = 0
            while True:
                d += (s[i] in '([') - (s[i] in ')]')
                i += 1
                if not d:
                    break
        elif re.match(r'[\w.:]', s[i]):
            i += 1
        elif k := re.match(r'\s*as\s+\w+', s[i:]):
            i += k.end()
        elif k := re.match(r'\s*\n\s*\.', s[i:]):
            i += k.end()
        else:
            return i


for f, l, c, op in sorted(seen, reverse=True):
    s = open(f, encoding='utf-8').read()
    lines = s.split('\n')
    a = sum(len(x) + 1 for x in lines[:l - 1]) + c - 1
    sym, fn = OP[op]
    if s[a] == '(' and re.match(r'\s*as\b|;', s[operand(s, a):]) is not None or s[a] == '(' and not re.match(rf'\s*\{sym}', s[operand(s, a):]):
        a += 1                                         # the span includes the parentheses
    m = operand(s, a)
    e = m
    k = re.match(r'\s*(\S)(=?)\s*', s[m:])
    if k.group(2):                                     # x -= y
        e = operand(s, m + k.end())
        left, right = s[a:m], s[m + k.end():e]
        new = f'{left} = {left}.{fn}({right})'
    elif k.group(1) == sym:
        e = operand(s, m + k.end())
        left, right = s[a:m].strip(), s[m + k.end():e].strip()
        if sym != '*' and (q := re.match(r'\s*\*', s[e:])):
            print('BY HAND', f, l, c, op, lines[l - 1].strip())
            continue
        new = (f'({left})' if re.search(r'\bas\b|^[*-]', left) else left) + f'.{fn}({right})'
    else:
        print('BY HAND', f, l, c, op, lines[l - 1].strip())
        continue
    fn_text = s[s.rfind('\npub unsafe extern', 0, a):a]
    unsigned = any(re.search(rf'\b{n}: u(8|16|32|64|size)\b', fn_text) for n in re.findall(r'(?<![\w.])[a-z_]\w*(?![\w(])', s[a:e]))
    if not unsigned and not re.search(r'qs_offsets|\bu(8|16|32|64|size)\b', s[a:e]):
        print('SIGNED?', f, l, c, op, lines[l - 1].strip())
        continue
    print(f'{f}:{l}: {" ".join(s[a:e].split())}  ->  {" ".join(new.split())}')
    open(f, 'w', encoding='utf-8').write(s[:a] + new + s[e:])
