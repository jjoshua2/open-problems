"""Recheck the reduction, witnesses and interpolants on all 48,400 configurations."""
from saturation import setup,sectors,pins
from spin_repair import raising
from independent import independent_hopping
from sat_uniform import bracket
from fractions import Fraction as F
from scipy import sparse
import numpy as np
import csv

def rows(file):
    with open(file+'.csv') as f:return list(csv.DictReader(f))
def dot(a,b):
    return sum(int(x)*int(y) for x,y in zip(a,b))

def audit():
    if not __debug__:raise RuntimeError('Assertions required')
    m,T,d,f,p=setup()
    R,_=independent_hopping(m)
    sing=pins(m)[0]
    assert np.array_equal(T@sing,-264*sing)
    assert np.array_equal(R@f,-112*f)
    up=raising(m,3).astype(np.int64);spin=up.T@up
    for v,s in [(sing,0),(p,2),(f,3)]:assert np.array_equal(spin@v,s*(s+1)*v)
    assert (spin@T!=T@spin).nnz==0 and (spin@R!=R@spin).nnz==0
    assert (spin.multiply(d[:,None])!=spin.multiply(d[None,:])).nnz==0
    bm=[];state={}
    for i,_,B,ids,M,W,k,q in sectors():
        bm.append(B)
        if i in (0,6):state[i]=B,ids
        def invariant(mat):
            piece=mat@B;coord=(B.T@piece).tocsr()
            div=np.repeat(W,np.diff(coord.indptr))
            assert not np.any(coord.data%div)
            coord.data//=div
            assert (B@coord!=piece).nnz==0
        for h in [T,R,spin]:invariant(h)
        assert (B.multiply(d[:,None])!=B.multiply(k[None,:])).nnz==0
    allB=sparse.hstack(bm,format='csr')
    check=allB.T@allB
    assert allB.shape==(48400,48400) and check.nnz==48400 and min(check.diagonal())>0
    print('Orthogonal basis, invariant for T at both endpoints, D and spin squared. Pins verified.',flush=True)
    def witness(name):
        b,ids=state[0 if name in ('early','singlet') else 6]
        r=rows('sat_'+name)
        assert np.array_equal(ids,[int(t['leader']) for t in r])
        v=b@np.array([int(t['integer']) for t in r],dtype=np.int64)
        assert abs(v).max()<2**46
        x=T@v;z=d*v
        return v,x,z
    data={k:witness(k) for k in ('early','singlet','middle','six','last')}
    def bound(name,u,sep=None):
        v,x,z=data[name]
        scale=u.denominator*20
        h=[int(a)*u.denominator+int(b)*u.numerator*20 for a,b in zip(x,z)]
        norm=dot(v,v)
        mu=F(dot(v,h),scale*norm)
        if sep is None:return mu
        var=F(dot(h,h),scale**2*norm)-mu**2
        assert var>=0 and sep>mu
        return mu-var/(sep-mu),mu
    lines=rows('sat_lines')
    assert len(lines)==14
    for r in lines:
        tag={'before':'singlet','bracket':'singlet','late':'six','early':'early'}.get(r['test'],'middle')
        assert F(r['floor'])-bound(tag,F(r['U']))==F(r['strength'])>0
    a,b=F(3),F(25,8)
    assert (F(-23,2)-bound('singlet',b))/(4-b)>bound('middle',a)+12
    crossings=rows('sat_crossings')
    assert len(crossings)==4
    for j,r in enumerate(crossings):
        u=F(r['U'])
        if j<2:
            sep=-12+F(3,10)*(u-2)
            a,b=bound('singlet',u,sep);l,h=bound('middle',u,sep)
        else:
            a,b=bound('last',u,F(-227,20));l=h=F(-57,5)
        assert a-h==F(r['lower'])<=F(r['upper'])==b-l
        assert (b-l<0 if j%2==0 else a-h>0)
        print('full space',r['crossing'],r['U'],float(a-h),float(b-l),flush=True)
    v=np.concatenate([np.load(f'sat_vec{i}.npz')['v'] for i in range(3)])
    B=state[6][0]
    for j in range(65):
        x=B@v[j]
        if j>0 and dot(y,x)<0:v[j]*=-1;x=-x
        y=x
        if j==0:
            # A single fixed trial below the three corners of the U>=7 triangle.
            for t,u,floor in [(F(1,3),7,F(-34,3)),(1,7,F(-113,10)),(1,9,F(-56,5))]:
                e=F(dot(x,T@x),20)*(1-t)+F(dot(x,R@x),10)*t+u*dot(x,d*x)
                margin=floor-e/dot(x,x)
                assert margin>0
                print('triangle',t,u,'margin',float(margin),flush=True)
        assert np.array_equal(B@((T@x)[state[6][1]]),T@x)
        assert np.array_equal(B@((R@x)[state[6][1]]),R@x)
    # Independent interpolation in the original basis at 64 midpoints.
    # Half-integer grid gives integer barycentric weights after clearing denominators.
    from math import prod
    for j in range(64):
        start=max(0,min(j-2,58))
        a=F(2*j+1,2)-start
        w=[prod((a-l)/(g-l) for l in range(7) if l!=g) for g in range(7)]
        scale=max(b.denominator for b in w)
        w=[int(b*scale) for b in w]
        assert sum(map(abs,w))*2**46<2**61
        x=B@(np.array(w,dtype=np.int64)@v[start:start+7])
        # Python integers for contractions after interpolation.
        y=[B@v[start+l] for l in range(7)]
        def apply(M):
            cols=[M@z for z in y]
            return [sum(a*int(b) for a,b in zip(w,r)) for r in zip(*cols)]
        t=F(2*j+1,128)
        n=dot(x,x);occ=dot(x,d*x)
        energy=(1-t)*F(dot(x,apply(T)),20)+t*F(dot(x,apply(R)),10)
        l,h=bracket((t-7)/20)
        assert l==((t-57)*n/5-energy)/occ and h-l==F(1,10**14)
    print('All 65 full-space knot actions and 64 midpoint Rayleigh identities passed.')
if __name__=='__main__':audit()
