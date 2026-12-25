"""kfl2.py with its two-sided steps done by the compiled library of the floors thread (tests and fits only)"""
import sys,ctypes; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); import kfl2 as K, numpy as np
lib=ctypes.CDLL(__import__('os').environ['KAG_ENT']+'/build/libwords.so'); ptr=lambda a:a.ctypes.data_as(ctypes.c_void_p); PROG={}
def program(s,w,S,dt):
    key=(s.N,tuple(w),S,dt)
    if key not in PROG:
        I=[];M=[];first=[0]
        for x in w:
            j,t=(x,0) if isinstance(x,int) else x; i,k,c,o,a,b,f=s.step(j,S); m=(-c,o,o,c) if t==0 else (a,-b,b,a) if t==1 else (a,b,-b,a); n=0
            if t==0 and len(f): I.append(np.stack([f,f],1)); M.append(np.tile([-1.,0,0,0],(len(f),1))); n+=len(f)
            I.append(np.stack([i,k],1)); M.append(np.concatenate(m,1)); n+=len(i); first.append(first[-1]+n)
        PROG[key]=(np.array(first,np.int64),np.concatenate(I).astype(np.int32).ravel(),np.concatenate(M).astype(dt).ravel())
    return PROG[key]
def both(s,w,S,A):
    A=np.ascontiguousarray(A)
    if not len(w): return A.copy()
    first,i,m=program(s,w,S,A.dtype.type); out,tmp=np.empty_like(A),np.empty_like(A)
    (lib.both32 if A.dtype==np.float32 else lib.both64)(ptr(A),ptr(out),ptr(tmp),ctypes.c_int64(len(A)),ctypes.c_int64(len(w)),ptr(first),ptr(i),ptr(m)); return out
slow=K.Paths.both; K.Paths.both=both
if __name__=='__main__':
    rng=np.random.default_rng(0); P=K.paths(10); w=K.word([3,1,4,0,5,9,2,6,8,7])+[(2,1),(6,1),(8,-1)]
    for S,n in P.dim.items():
        a=rng.normal(size=(n,n)); a+=a.T
        for dt in (np.float32,np.float64): print(S,n,abs(both(P,w,S,a.astype(dt))-slow(P,w,S,a.astype(dt))).max())
