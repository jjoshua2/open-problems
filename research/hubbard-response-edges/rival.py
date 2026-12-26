"""Exact S=2 witness against S=3 at U=6, t'=-7/20. Default check uses Python integers only."""
from fractions import Fraction as F
from itertools import combinations
from collections import defaultdict
import sys

def basis(n):
    return [sum(1<<j for j in c) for c in combinations(range(12),n)]
states=[(p,1<<j) for p in basis(5) for j in range(12)]
ids={s:i for i,s in enumerate(states)}

def raise_map():
    # Up sites first. Annihilate the single down electron, then insert at that up site.
    R=defaultdict(list)
    for k,(p,b) in enumerate(states):
        if not p&b:R[p|b].append((k,(-1)**(5+(p&(b-1)).bit_count())))
    assert len(R)==924 and all(len(v)==6 for v in R.values())
    return R

def generate():
    import numpy as np
    from scipy.linalg import eigh
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'hubbard-shell-sectors'))
    from blocks import Graph,sector,extend
    T,d,P,_=sector(Graph(4,3,'PP',3,-.35),2)
    A,D,k,B=extend(T,d,P,6)
    for j in range(7):
        m=k<=j
        w,c=eigh(A[np.ix_(m,m)]+np.diag(6*D[m]),subset_by_index=(0,0))
        print('depth',j,'rank',int(m.sum()),'total',float(w[0]))
    x=B@c[:,0]
    if x[np.argmax(abs(x))]<0:x=-x
    a=list(map(int,np.rint(x*10**8)))
    # 6 I - S^- S^+ on M=2 removes the whole S=3 component after rounding.
    u=[6*t for t in a]
    for row in raise_map().values():
        v=sum(s*a[k] for k,s in row)
        for k,s in row:u[k]-=s*v
    with open('spin2_035.txt','w') as f:
        for z in u:print(z,file=f)

def hopping(diagonal):
    # Both directions, so the Rayleigh numerator below has no extra factor two.
    steps=[(1,1),(-1,1),(1,-1),(-1,-1)] if diagonal else [(1,0),(-1,0),(0,1),(0,-1)]
    for i in range(12):
        for dx,dy in steps:
            j=(i%4+dx)%4+4*((i//4+dy)%3)
            a,b=sorted((i,j))
            yield 1<<i,1<<j,(1<<b)-(2<<a)

def numerator(u,diagonal):
    val=0
    for i,j,inside in hopping(diagonal):
        for k,(p,q) in enumerate(states):
            if p&i and not p&j:
                val-=(-1)**((inside&p).bit_count())*u[k]*u[ids[p^i^j,q]]
            if q&i:val-=u[k]*u[ids[p,j]]
    return val

def check():
    if not __debug__:raise RuntimeError('Assertions required')
    with open('spin2_035.txt') as f:u=list(map(int,f))
    assert len(u)==len(states)==9504
    assert all(sum(s*u[k] for k,s in row)==0 for row in raise_map().values())
    N=sum(x*x for x in u)
    D=sum(x*x for (p,q),x in zip(states,u) if p&q)
    assert N>D>0
    A=numerator(u,False)
    B=numerator(u,True)
    p=F(-7,20)
    FM=-10+4*p
    trial=(A+B*p+6*D)/N
    cut=(FM*N-A-B*p)/D
    assert trial<FM and cut>F(60637,10000)
    print('norm, nearest, diagonal, double',N,A,B,D)
    print('S=2 total',trial,float(trial),'below S=3 per site by',float((FM-trial)/12))
    print('U exclusion below',cut,float(cut))
    print('line intercept, slope',float(F(-10*N-A,D)),float(F(4*N-B,D)))
if __name__=='__main__':
    if '--generate' in sys.argv:generate()
    check()
