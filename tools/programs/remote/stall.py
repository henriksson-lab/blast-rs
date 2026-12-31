"""Compares remote searches of NCBI's blastn and of this one with local servers that stop answering: how long they wait, how often they try,
and what they say. No other machine is contacted.

usage: stall.py <directory with NCBI's programs> <directory with ours> <work directory>
"""
import os,socket,threading,subprocess,time,sys,re
from concurrent.futures import ThreadPoolExecutor
DIRS=dict(zip(('ncbi','ours'),map(os.path.abspath,sys.argv[1:3]))); WORK=os.path.abspath(sys.argv[3])
SB='(version 1)(allow default)(deny network-outbound)(allow network-outbound (remote ip "localhost:*"))'
open(WORK+'/q.fa','w').write('>q\nACGTACGATCGATCGATCGACTAGCTAGCATCGATCAGCTAGCTACGAT\n')
H=b'HTTP/1.1 200 OK\r\nContent-Type: x-ncbi-data/x-asn-binary\r\n'
MODE={'silent':None,'half-header':H,'header':H+b'\r\n','half-body':H+b'\r\n0\x80','length':H+b'Content-Length: 100\r\n\r\n0\x80'}
def server(mode,n):
    s=socket.socket(); s.bind(('127.0.0.1',0)); s.listen(50); keep=[]
    def go():
        while True:
            c,_=s.accept(); keep.append(c); n.append(time.time())
            if MODE[mode]:
                
                try: c.recv(65536); c.sendall(MODE[mode])
                except OSError: pass
    threading.Thread(target=go,daemon=True).start(); return s.getsockname()[1]
def one(a):
    side,mode,env=a; n=[]; port=server(mode,n)
    p=DIRS[side]
    e={'PATH':'/usr/bin:/bin','HOME':WORK,'NCBI_DONT_USE_NCBIRC':'1','BLAST_USAGE_REPORT':'false','CONN_LBSMD_DISABLE':'1','CONN_DISPD_DISABLE':'1','CONN_LOCAL_ENABLE':'1','BLAST4_CONN_LOCAL_SERVER_1':f'HTTP 127.0.0.1:{port} /x/blast4.cgi',**env}
    t=time.time()
    try:
        r=subprocess.run(['/usr/bin/sandbox-exec','-p',SB,p+'/blastn','-query',WORK+'/q.fa','-db','nt','-remote'],env=e,stdin=subprocess.DEVNULL,capture_output=True,timeout=170)
        c,err=r.returncode,r.stderr.decode('latin-1')
    except subprocess.TimeoutExpired as x: c,err='killed',(x.stderr or b'').decode('latin-1')
    err=re.sub(r'127.0.0.1:\d+','HOST',err); err=re.sub(r'\[\d+\]@','[N]@',err); err=re.sub(r'platform=[\w.-]*','platform=X',err); err=re.sub(r'T0 .*Error: ','T0 ',err); err=re.sub(r'ncbi::CRPCClient_Base::x_Ask\(\) ','',err)
    return side,mode,env,c,round(time.time()-t),len(n),err
E=[{"CONN_TIMEOUT":"2"},{"CONN_TIMEOUT":"1.5","CONN_MAX_TRY":"1"},{"CONN_TIMEOUT":"0"}]
jobs=[(s,m,e) for e in E for m in MODE for s in ('ncbi','ours')]
with ThreadPoolExecutor(30) as ex: res=list(ex.map(one,jobs))
for a,b in zip(res[::2],res[1::2]):
    print(a[1],a[2],'NCBI',a[3:6],'ours',b[3:6],'same text' if a[6]==b[6] else 'TEXT DIFFERS')
    if a[6]!=b[6]: print('  N',a[6][:900]);print('  O',b[6][:900])
