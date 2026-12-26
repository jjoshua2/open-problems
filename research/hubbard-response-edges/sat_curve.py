"""Uniform bounds on the saturation boundary for -7/20 <= p <= -3/10."""
from fractions import Fraction as F
import numpy as np
import csv,sys,time,ctypes as ct
from saturation import sectors
from independent import independent_hopping,verify
from ferro import matrices
from scipy.sparse.linalg import eigsh
from analyze import save

def block():
    m,T,d,f=matrices()
    i,sign,B,ids,A,W,k,q=next(e for e in sectors() if e[0]==6)
    C=(B.T@T@B).tocsr()
    assert (T!=independent_hopping(m)[0]).nnz==0
    return A,C,W,k,q

def endpoint():
    M,T,W,k,q=block()
    lib=ct.CDLL('./integer_gram.so')
    ok=verify(lib,T,W,k,q,18,1,F(223,2),39)
    print('p = -3/10, U = 9, block 6, spin 2 pin, floor -223/20, integer margin',ok,flush=True)

N=64
def propose(A,C,W,k):
    # Floating iteration proposes integer vectors only. No floating numbers in bounds().
    scale=1/np.sqrt(W)
    def sym(M):return M.astype(float).multiply(scale[None,:]).multiply(scale[:,None]).tocsr()
    L=sym(A)/20;D=sym(2*C-A)/20
    prev=np.random.default_rng(668).normal(size=len(W))
    u=6.0643;slope=4
    for j in range(N+1):
        t=j/N
        M=L+D*t
        for _ in range(6):
            H=M.copy();H.setdiag(H.diagonal()+k*u)
            e,v=eigsh(H,k=1,which='SA',v0=prev,tol=3e-13,ncv=28)
            prev=v[:,0]
            occ=prev**2@k
            res=e[0]+11.4-.2*t
            if abs(res)<2e-12:break
            u-=res/occ
        if prev[np.argmax(abs(prev))]<0:prev=-prev
        yield np.rint(2**45*scale*prev).astype(np.int64)
        slope=(.2-prev@(D@prev))/occ
        u+=slope/N

def bounds(A,C,W,k,j,v):
    # R=20(H-E_F). In this block lambda_2(R)>1 for U >= 6+3t.
    assert v.dtype==np.int64 and np.all(abs(v)<2**46) and np.any(v)
    def act(M):
        assert abs(M).sum(axis=1).max()<2**16
        a=M@v
        assert not np.any(a%W) and max(abs(a//W))<2**57
        return a//W
    x=act(A)+228*v
    y=2*act(C)-act(A)-4*v
    z=20*k*v
    t=F(j,N)
    def dot(a,b):return sum(int(r)*int(s)*int(w) for r,s,w in zip(a,b,W))
    occ=dot(z,v)
    assert occ>0
    base=F(-dot(x,v),occ);slope=F(-dot(y,v),occ)
    lo=base+t*slope
    den=10**11
    hi=F(int(lo*den)+1,den)
    assert 6+3*t<lo<hi
    h=N*den
    vec=[int(a)*h+int(b)*j*den+int(c)*int(hi*den)*N for a,b,c in zip(x,y,z)]
    margin=h*dot(v,vec)-dot(vec,vec)
    assert margin>0
    return dict(index=j,p=(t-7)/20,t=t,intercept=base,slope=slope,lower=lo,upper=hi,
                int_margin=margin,estimate=round(float(lo),11))

def envelope(rows):
    out=[]
    assert rows[0]['intercept']>6 and rows[0]['slope']>3
    for a,b in zip(rows,rows[1:]):
        chord=(b['upper']-a['upper'])*N
        d=(a['intercept']-b['intercept'])/(b['slope']-a['slope'])
        assert a['slope']<chord<b['slope'] and a['t']<d<b['t']
        gap=a['upper']+chord*(d-a['t'])-(a['intercept']+d*a['slope'])
        assert 0<gap<F(1,1000)
        out.append(dict(left=a['index'],right=b['index'],kink=d,max_width=gap,
                        width_decimal=float(gap)))
    return out

def curve(generate=False):
    A,C,W,k,q=block()
    if generate:
        vecs=[]
        for i,v in enumerate(propose(A,C,W,k)):
            vecs.append(v)
            if i%8==0:print(i,bounds(A,C,W,k,i,v)['estimate'],flush=True)
        for i,part in enumerate(np.array_split(vecs,3)):
            np.savez_compressed(f'sat_vec{i}.npz',v=part)
    vs=np.concatenate([np.load(f'sat_vec{i}.npz')['v'] for i in range(3)])
    assert vs.shape==(N+1,len(k))
    r=[bounds(A,C,W,k,j,v) for j,v in enumerate(vs)]
    intervals=envelope(r)
    save('sat_boundary.csv',r);save('sat_width.csv',intervals)
    print('knots',len(r),'first/last slopes dU/dp',*[20*float(a['slope']) for a in (r[0],r[-1])])
    print('max width',max(x['width_decimal'] for x in intervals))
    print('midpoint below endpoint chord',float((r[0]['lower']+r[-1]['lower'])/2-r[N//2]['upper']))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    if '--pin' in sys.argv:endpoint()
    else:curve('--generate' in sys.argv)
