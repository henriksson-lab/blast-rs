"""usage: profile.py BINARY args...: runs the program with macOS `sample` and prints the functions and the source lines where the time goes. env: S seconds (20), L lines (18)"""
import collections,os,re,subprocess,sys,tempfile
exe=os.path.realpath(sys.argv[1]); S=os.environ.get('S','20'); L=int(os.environ.get('L','18'))
f=tempfile.mktemp(); p=subprocess.Popen([exe]+sys.argv[2:],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
subprocess.run(['sample',str(p.pid),S,'1','-mayDie','-file',f],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL); p.kill(); t=open(f).read(); os.unlink(f)
g=t.split('Call graph:')[1].split('Total number in stack')[0].split('\n'); rows=[]
for l in g:
    m=re.match(r'^([ +!:|]*)(\d+) (.*)$',l)
    if m: rows.append((len(m.group(1)),int(m.group(2)),m.group(3)))
top=collections.Counter(); fn=collections.Counter(); load=None
for i,(d,n,x) in enumerate(rows):
    own=n; j=i+1
    while j<len(rows) and rows[j][0]>d:
        if rows[j][0]==d+2 or rows[j][0]==min(r[0] for r in rows[i+1:j+1]): own-=rows[j][1]
        j+=1
        if own<=0: break
    if own<=0: continue
    name=x.split('  (in ')[0]; fn[name]+=own; m=re.search(r'load address (0x[0-9a-f]+) \+ (0x[0-9a-f,x.]+) +\[(0x[0-9a-f]+)',x)
    m2=re.search(r'\[(0x[0-9a-f]+)',x)
    if m2 and '(in %s)'%os.path.basename(exe) in x: top[m2.group(1)]+=own
m=re.search(r'Load Address: +(0x[0-9a-f]+)',t) or re.search(r'\n +(0x[0-9a-f]+) - +0x[0-9a-f]+ \+?%s'%re.escape(os.path.basename(exe)),t); load=m.group(1)
total=sum(fn.values()); short=lambda s: re.sub(r'^_RN.*?(?:core|)\d+([A-Za-z_]\w*?)$',r'\1',s)[-60:]
for n,c in fn.most_common(10): print('%5.1f%%  %s'%(100*c/total,short(n)))
a=list(top); r=subprocess.run(['atos','-o',exe,'-l',load]+a,capture_output=True,text=True).stdout.split('\n'); lines=collections.Counter()
for x,s in zip(a,r): m=re.search(r'\(([^()]*:\d+)\)$',s); lines[(m.group(1) if m else s)[-60:]]+=top[x]
print(); 
for n,c in lines.most_common(L): print('%5.1f%%  %s'%(100*c/total,n))
