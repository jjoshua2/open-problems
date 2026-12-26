"""Recompute every stored upper and residual bound on the unreduced 48,400-state space."""
from fractions import Fraction as F
import csv
import numpy as np
from scipy import sparse
from interval import matrices,parts,A,B,EA,EB,DEN,LO,HI,pins,independent_hopping
from spin_repair import raising

def records(name):
    with open(name) as file:return list(csv.DictReader(file))

def main():
    if not __debug__:raise RuntimeError('Assertions are required')
    m,T,D,f=matrices()
    t,d=independent_hopping(m)
    assert (t!=T).nnz==0 and np.array_equal(d,D)
    assert max(abs(t).sum(axis=1).A1)<2**12 and int(max(d))==3
    u=raising(m,3).astype(np.int64)
    p=pins(m);p[7]=f
    assert not np.any(d*f) and np.array_equal(t@f,-112*f)
    # Integer eigenvalue of S^2 in the balanced sector and kinetic ground vector at zero U.
    for i,s in [(0,0),(6,2),(7,3)]:
        assert np.any(p[i]) and np.array_equal(u.T@(u@p[i]),s*(s+1)*p[i])
    assert np.array_equal(t@p[0],-136*p[0])
    allcols=[];sub={}
    for i,sig,R,ids,M,W,k,z in parts(m,t,d,f):
        allcols.append(R)
        if i in p:assert np.array_equal(R@p[i][ids],p[i])
        if i in (0,6):sub[i]=R,ids
        # Check invariance without relying on the constructive projection formula.
        assert (sparse.diags(d, dtype=np.int64)@R!=R@sparse.diags(k,dtype=np.int64)).nnz==0
        g=t@R
        assert (R@g[ids,:]!=g).nnz==0
    r=sparse.hstack(allcols,format='csr')
    g=r.T@r
    assert g.shape==(48400,48400) and min(g.diagonal())>0
    assert (g-sparse.diags(g.diagonal(),dtype=np.int64)).nnz==0
    print('Full-space orthogonality, invariance, hopping, spin and kinetic labels passed')
    def load(i,path,col):
        R,ids=sub[i]
        rows=records(path)
        assert np.array_equal(ids,[int(row['leader']) for row in rows])
        v=[int(row[col]) for row in rows]
        assert max(map(abs,v))<2**46
        a=R@np.array(v,dtype=np.int64)
        assert np.any(a) and max(abs(a))<2**46
        return list(map(int,a)),list(map(int,t@a)),list(map(int,d*a))
    def dot(a,b):return sum(x*y for x,y in zip(a,b))
    expected={(0,2,0):F(-66,5),(0,2,3):F(-12),(0,4,3):F(-12),(0,4,5):F(-23,2),
              (0,A,3):F(-12),(0,A,A):EA,(0,A,B):F(-11635,1000),
              (6,6,5):F(-23,2),(6,6,7):F(-113,10),(6,B,B):EB,(6,B,7):F(-113,10),
              (6,B,A):F(-11635,1000),(6,9,9):F(-113,10)}
    for r in records('interval_trials.csv'):
        i,k,x=int(r['block']),F(r['training_U']),F(r['check_U'])
        e=expected.pop((i,k,x))
        a,b,h=load(i,'interval_%d.csv'%i,'U'+str(k).replace('/','_'))
        norm=dot(a,a)
        val=F(dot(a,b),10*norm)+x*F(dot(a,h),norm)
        assert e==F(r['ceiling']) and 0<e-val==F(r['margin'])
    assert not expected
    print('13 affine endpoint inequalities passed')
    def bound(i,x,tag):
        a,b,h=load(i,'witness_%s_%d.csv'%(tag,i),'integer')
        scale=10*x.denominator
        v=[x.denominator*j+10*x.numerator*k for j,k in zip(b,h)]
        norm=dot(a,a)
        mean=F(dot(a,v),norm*scale)
        residual=[j*mean.denominator-y*scale*mean.numerator for j,y in zip(v,a)]
        variance=F(dot(residual,residual),norm*(scale*mean.denominator)**2)
        ceiling=F(-12)+(x-3)/4 if tag=='first' else F(-111,10)
        assert mean<ceiling
        return mean-variance/(ceiling-mean),mean
    rows=records('refined.csv')
    assert len(rows)==4
    for j,row in enumerate(rows):
        x=F(row['U']);tag=row['crossing']
        if j<2:
            assert tag=='first' and 3<A<x<B<5
            a,b=bound(0,x,tag);c,e=bound(6,x,tag)
        else:
            assert tag=='last' and 11<F(LO,DEN)<x<F(HI,DEN)
            a,b=bound(6,x,tag);c=e=F(-56,5)
        assert a-e==F(row['lower']) and b-c==F(row['upper'])
        if j%2:
            assert a-e>0 and x-F(rows[j-1]['U'])==F(1,10**14)
        else:assert b-c<0
        print(tag,row['U'],'lower and upper match exactly, sign',1 if j%2 else -1)
    print('All checks passed')
if __name__=='__main__':main()
