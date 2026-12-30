"""Gives a zero value to locals that rustc cannot prove are set before use (E0381).
C leaves them undefined on those paths, so any value is as good."""
import collections, json, os, re, subprocess
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _ in range(8):
    out = subprocess.run(['cargo', 'check', '--features', 'internals', '--message-format=json'], cwd=ROOT, capture_output=True, text=True).stdout
    todo = collections.defaultdict(set)
    for l in out.splitlines():
        d = json.loads(l).get('message') or {}
        if (d.get('code') or {}).get('code') == 'E0381':
            for sp in d['spans']:
                if 'binding declared here' in (sp.get('label') or ''):
                    todo[sp['file_name']].add(sp['line_start'])
    if not todo:
        break
    n = 0
    for f, ls in todo.items():
        s = open(f'{ROOT}/{f}', encoding='utf-8').read().split('\n')
        for i in ls:
            k = re.match(r'(\s*let mut \w+: )(.*?);(.*)$', s[i - 1])
            if not k:
                print('by hand:', f, i, s[i - 1])
                continue
            t = k.group(2)
            z = ('core::ptr::null_mut()' if t.startswith('*mut') else 'core::ptr::null()' if t.startswith('*const') else '0.0' if t in ('f64', 'f32')
                 else 'None' if t.startswith('Option') or t in ('BlastHitSavingFn',) else '0')
            s[i - 1] = f'{k.group(1)}{t} = {z};{k.group(3)}'
            n += 1
        open(f'{ROOT}/{f}', 'w', encoding='utf-8').write('\n'.join(s))
    print('initialised', n)
    if not n:
        break
