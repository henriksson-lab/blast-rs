# the same Seq-entry of gen.py in BER
import re,sys
def tl(t,v): return bytes([t,0x80])+v+b'\0\0'
def pr(t,v):
    n=len(v); return bytes([t])+(bytes([n]) if n<128 else bytes([0x82,n>>8,n&255]))+v
I=lambda n: (lambda v: pr(2,v))(n.to_bytes(n.bit_length()//8+1,'big'))
E=lambda n: pr(10,bytes([n]))
S=lambda s: pr(26,s.encode())
C=lambda n,v: tl(0xA0+n,v)
o=sys.argv[1]
for f in ('r1','r2','inter'):
    t=open(o+'/'+f+'.asn').read(); out=b''
    for e in t.split('Seq-entry ::= ')[1:]:
        i=re.search(r'id \{ local str "([^"]*)"',e)[1]; ti=re.search(r'descr \{ title "([^"]*)"',e); sq=re.search(r'iupacna "([^"]*)"',e)[1]; q=re.search(r"values '([^']*)'H",e)[1]
        inst=tl(0x30,C(0,E(2))+C(1,E(3))+C(2,I(len(sq)))+C(6,C(0,pr(0x41,sq.encode()))))
        b=C(0,tl(0x31,C(0,C(1,S(i)))))
        if ti: b+=C(1,tl(0x31,C(5,S(ti[1]))))
        b+=C(2,inst)
        g=tl(0x30,C(0,S("Phred Quality"))+C(2,C(3,C(0,C(1,S(i)))))+C(7,I(len(q)//2))+C(8,C(2,tl(0x30,C(0,I(60))+C(1,I(0))+C(2,I(0))+C(3,pr(4,bytes.fromhex(q)))))))
        b+=C(3,tl(0x31,tl(0x30,C(3,C(3,tl(0x31,g))))))
        out+=C(0,tl(0x30,b))
    open(o+'/'+f+'.asnb','wb').write(out)
