"""Rebuild unreduced images, then check every knot and midpoint using direct rational moments."""
import numpy as np
import csv
from math import lcm,prod
from fractions import Fraction as F
from itertools import combinations
from types import SimpleNamespace
from first_uniform import bracket as first
from sat_uniform import bracket as last
from ferro import parts
from independent import independent_hopping

def images():
    m=SimpleNamespace(occ=np.array(list(combinations(range(12),3))))
    R,d=independent_hopping(m)
    T=R.copy();T.data=T.data*2+np.sign(T.data)*(abs(T.data)==3)
    Y=2*R-T
    assert abs(T).sum(1).max()<1024 and abs(Y).sum(1).max()<=24
    assert Y.nnz>0 and max(d)<=3 and min(d)>=0
    for sid,sig,B,ids,M,W,k,z in parts(m,T,d,d*0):
        if sid not in (0,6):continue
        tag='s' if sid==0 else 'q'
        a=np.vstack([np.load('first_'+tag+str(i)+'.npz')['v'] for i in range(4)])
        assert a.shape==(65,len(ids)) and a.dtype==np.int64 and abs(a).max()<2**46
        # Every nonzero row of B carries one sign. The representative rows are +1.
        assert abs(B).sum(axis=1).max()==1 and (B[ids].diagonal()==1).all()
        A=B@a.T
        assert A.shape==(48400,65) and np.array_equal(A[ids],a.T)
        def compress(v):
            r=v[ids].copy()
            assert np.array_equal(B@r,v)
            return r.T.astype(object)
        # Act on the full 48400 configurations. Compress only after exact sign checks.
        yield W.astype(object),[compress(A),compress(T@A),compress(Y@A),compress(d[:,None]*A)]
        print('full lifts checked',sid,sig,len(ids),flush=True)

def interpolated(block,j):
    W,acts=block
    if j%2==0:return W,[v[j//2] for v in acts]
    z=F(j,2)
    start=max(0,min(j//2-6,52))
    knots=range(start,start+13)
    c=[prod((z-k)/(i-k) for k in knots if i!=k) for i in knots]
    assert sum(c)==1 and sum(a*i for a,i in zip(c,knots))==z
    L=lcm(*(a.denominator for a in c))
    w=np.array([int(a*L) for a in c],dtype=object)
    return W,[w@v[start:start+13] for v in acts]

def bounds(state,t,U):
    W,(v,X,Y,D)=state
    L=20*lcm(t.denominator,U.denominator)
    a=(L//20)*X+int(t*L/20)*Y+int(U*L)*D
    n=v@(W*v)
    mean=F(v@(W*a),L*n)
    var=F(a@(W*a),L*L*n)-mean**2
    C=-12+(23-3*t)*(U-2-t)/80
    assert n>0 and C-mean>F(1,100) and 0<=var<F(1,10**10)
    return mean-var/(C-mean),mean

def audit():
    if not __debug__:raise RuntimeError('Assertions required')
    s,q=list(images())
    margins=[]
    for j in range(129):
        t=F(j,128);p=(t-7)/20
        A,B=first(p)
        assert 2+2*t<A<B<(7+3*t)/2<6+3*t<last(p)[0]
        assert B-A==F(2,10**15)
        states=[interpolated(v,j) for v in [s,q]]
        for U,(winner,loser) in [(A,states),(B,states[::-1])]:
            gap=bounds(loser,t,U)[0]-bounds(winner,t,U)[1]
            assert gap>0
            margins.append(gap)
    print('129 positions, 258 strict comparisons. Smallest Temple separation',float(min(margins)))
    with open('first_inverse.csv') as f:
        for row in csv.DictReader(f):
            a,b=map(F,[row['lower_p'],row['upper_p']])
            assert a<b and first(a)[1]<F(row['U'])<first(b)[0]
    print('inverse checks passed')
if __name__=='__main__':audit()
