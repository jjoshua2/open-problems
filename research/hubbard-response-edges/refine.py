"""Exact rational bounds using a rank-one exclusion and the variance of an integer witness."""
from fractions import Fraction as F
import numpy as np
import csv,sys,ctypes
from interval import A,B,DEN,LO,HI,matrices,parts,pins,verify,low
from analyze import save

def moments(M,W,d,v):
    # B^T B=W, B^T(10 T)B=M. Acting on the unnormalized basis uses W^{-1}M.
    assert v.dtype==np.int64 and M.dtype==np.int64
    assert max(map(abs,map(int,v)))<2**46 and max(abs(M).sum(axis=1).A1)<2**16
    t=M@v
    assert not np.any(t%W)
    t=t//W
    v=list(map(int,v));t=list(map(int,t));d=list(map(int,d))
    u=[x*j for x,j in zip(v,d)]
    def dot(a,b):return sum(int(k)*x*y for k,x,y in zip(W,a,b))
    norm=dot(v,v)
    assert norm>0
    T=F(dot(t,v),10*norm); D=F(dot(u,v),norm)
    tt=F(dot(t,t),100*norm); two=F(dot(t,u),5*norm); dd=F(dot(u,u),norm)
    def bounds(U,ceiling):
        mean=T+U*D
        var=tt+U*(two+U*dd)-mean**2
        assert var>=0 and mean<ceiling
        return mean-var/(ceiling-mean),mean
    return bounds

def refine(generate=False):
    if not __debug__:raise RuntimeError('Assertions are required')
    m,T,D,f=matrices()
    p=pins(m)
    bounds={}; certificates=[]
    for i,sig,R,ids,M,W,k,z in parts(m,T,D,f):
        if i not in (0,6):continue
        if i==6:
            assert np.array_equal(R@p[i][ids],p[i])
            pin=R.T@p[i];pin//=np.gcd.reduce(pin)
            lib=ctypes.CDLL('./integer_gram.so')
            margin=verify(lib,M,W,k,pin,11,0,111,39)
            print('int128 at U=11, H6 > -11.1 on pin complement',margin,flush=True)
        for label,u in [('first',4.80578755084)]+([('last',11.51494702656)] if i==6 else []):
            name='witness_'+label+'_'+str(i)+'.csv'
            if generate:
                v=np.rint(low(M,W,k,u)[1][:,0]*2**45).astype(np.int64)
                save(name,[dict(leader=j,integer=h) for j,h in zip(ids,v)])
            with open(name) as file:rows=list(csv.DictReader(file))
            assert np.array_equal(ids,[int(r['leader']) for r in rows])
            v=np.array([int(r['integer']) for r in rows],np.int64)
            bounds[label,i]=moments(M,W,k,v)
    for label,l,r in [('first',A,B),('last',F(LO,DEN),F(HI,DEN))]:
        def difference(u):
            if label=='first':
                # On [3,5] all other eigenvalues in the two blocks exceed the chord.
                ceiling=F(-12)+(u-3)/4
                lo,hi=bounds[label,0](u,ceiling)
                a,b=bounds[label,6](u,ceiling)
            else:
                assert u>=11
                lo,hi=bounds[label,6](u,F(-111,10))
                a=b=F(-56,5)
            return lo-b,hi-a
        # Use the upper Rayleigh values to suggest a small decimal bracket.
        Q=10**14
        left=int(l*Q);right=int(r*Q)+1
        while right-left>1:
            mid=(left+right)//2
            if sum(difference(F(mid,Q)))<0:left=mid
            else:right=mid
        assert l<F(left,Q)<F(right,Q)<r
        for k,sign in [(left,-1),(right,1)]:
            a,b=difference(F(k,Q))
            assert a<=b and min(sign*a,sign*b)>0
            value=str(k//Q)+'.'+str(k%Q).zfill(14)
            print(label,value,'difference interval',float(a),float(b),flush=True)
            certificates.append(dict(crossing=label,U=value,lower=a,upper=b))
    save('refined.csv',certificates)
if __name__=='__main__':refine('--generate' in sys.argv)
