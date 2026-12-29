import subprocess,sys,os,re
rep,off=sys.argv[1:3]; cx=rep+'/target/cxx/c++/ReleaseMT/bin/'; ours=rep+'/target/quick/release/'
if not os.path.isdir(ours): ours=rep+'/target/quick/'
import glob
c=[d for d in glob.glob(rep+'/target/quick/**/blastdbcmd',recursive=True) if os.access(d,os.X_OK)]
ours=os.path.dirname(min(c,key=len))+'/'
n=bad=0
for p in sorted(os.listdir(ours)):
    if not os.access(ours+p,os.X_OK) or os.path.isdir(ours+p) or '.' in p or '-' in p: continue
    src=off+'/' if os.path.exists(off+'/'+p) else cx
    if not os.path.exists(src+p): print('no original',p); continue
    for a in ('-xmlhelp','-help','-h'):
        r=[subprocess.run([d+p,a],stdin=subprocess.DEVNULL,capture_output=True,timeout=60) for d in (src,ours)]
        t=[(x.returncode,x.stdout,x.stderr) for x in r]
        n+=1
        if t[0]!=t[1]:
            l=[y.decode('latin1').splitlines() for y in (t[0][1]+t[0][2],t[1][1]+t[1][2])]
            d=[(x,y) for x,y in zip(*l) if x!=y]
            bad+=1; print(p,a,t[0][0],t[1][0],len(l[0]),len(l[1]),len(d),d[:1])
print(n,'compared',bad,'differ')
