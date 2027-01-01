"""Adaptive binary arithmetic coding of small whole numbers.  run.py has the matching decoder (`numbers`).

A number is written as its size in unary and a sign.  The probability of every bit is learned from the numbers before it, with a running mean of the
sizes as context.  On our data this takes 2 to 9 percent less room than lzma."""
import base64,numpy as np
class Model:
    """probability of a zero bit in every context, from counts"""
    def __init__(s): s.C={}
    def split(s,r,key):
        if key is None: return r>>1
        q=s.C.get(key)
        if q is None: q=s.C[key]=[2,4]
        return (r>>20)*((q[0]<<20)//q[1])
    def learn(s,b,key):
        if key is None: return
        q=s.C[key]; q[0]+=5*(1-b); q[1]+=5
        if q[1]>4000: q[0]=(q[0]>>1)+1; q[1]=(q[1]>>1)+2
def walk(n,bit,values=None):
    """the bits of n numbers, in order.  bit(key,b) codes b (encoder) or returns the next one (decoder, b None).  The context is a running mean of |x|"""
    out=[]; e=1<<12
    for i in range(n):
        x=None if values is None else values[i]; a=None if x is None else abs(x); L=e.bit_length(); c=4*L+(e>>L-3&3); s=max(L-15,0); k=0
        while bit((c,min(k,24)),None if x is None else int((a>>s)>k)): k+=1
        y=k
        for j in reversed(range(s)): y=2*y+bit(None,None if x is None else a>>j&1)
        if y and bit(None,None if x is None else int(x<0)): y=-y
        out.append(y); y=abs(y); e+=(y<<6)-(e>>6)
    return out
def encode(v):
    v=[int(x) for x in v]; M=Model(); low=0; r=1<<48; out=bytearray(4); st=[0,1<<48]          # st: low (below 2^64 relative to out), range
    def bit(key,b):
        a=M.split(st[1],key)
        if b: st[0]+=a; st[1]-=a
        else: st[1]=a
        M.learn(b,key)
        while st[1]<1<<32:
            q=st[0]>>32; st[0]=(st[0]&0xffffffff)<<16; st[1]<<=16          # the top 16 bits (and a carry) leave
            if q>>16:
                i=len(out)-1
                while out[i]==255: out[i]=0; i-=1
                out[i]+=1; q&=0xffff
            out.extend(q.to_bytes(2,'big'))
        return b
    got=walk(len(v),bit,v); assert got==v
    st[0]+=st[1]-1; q=st[0]
    if q>>48:
        i=len(out)-1
        while out[i]==255: out[i]=0; i-=1
        out[i]+=1; q&=(1<<48)-1
    out.extend(q.to_bytes(6,'big')); return bytes(out[4:])
def decode(data,n):
    M=Model(); pos=6; data=data+bytes(8); st=[int.from_bytes(data[:6],'big'),1<<48,6]
    def bit(key,b=None):
        a=M.split(st[1],key); b=int(st[0]>=a)
        if b: st[0]-=a; st[1]-=a
        else: st[1]=a
        M.learn(b,key)
        while st[1]<1<<32: st[0]=st[0]<<16|int.from_bytes(data[st[2]:st[2]+2],'big'); st[1]<<=16; st[2]+=2
        return b
    return walk(n,bit)
def text(v):
    """what run.py stores: the count (4 bytes) and the code, in base 85, in lines of 4000 characters"""
    v=np.asarray(v).astype(int); s=base64.b85encode(len(v).to_bytes(4,'big')+encode(v)).decode(); return '\n'.join(s[k:k+4000] for k in range(0,len(s),4000))
if __name__=='__main__':
    rng=np.random.default_rng(1); v=np.rint(rng.normal(size=20000)*np.linspace(40,0,20000)).astype(int); c=encode(v); assert decode(c,len(v))==v.tolist(); print(len(v),'numbers,',len(c),'bytes, read back without error')
