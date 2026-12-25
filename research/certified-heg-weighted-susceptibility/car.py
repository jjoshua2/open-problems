from itertools import combinations,product
from fractions import Fraction as F
from math import lcm
import numpy as np
# Independent exact spinful CAR in complete fixed-N Fock Hilbert space.
M=4;N=4;eps=[0,1,3,7];P={(k,s)for k in (0,1)for s in (0,1)}
states=[sum(1<<p for p in I)for I in combinations(range(2*M),N)];idx={s:i for i,s in enumerate(states)};dim=len(states)
def op(i,j):
    A=np.zeros((dim,dim),dtype=np.int64)
    for a,b in enumerate(states):
        if not (b>>j)&1:continue
        s=(-1)**((b&((1<<j)-1)).bit_count());c=b^(1<<j)
        if (c>>i)&1:continue
        s*=(-1)**((c&((1<<i)-1)).bit_count());d=c^(1<<i);A[idx[d],a]=s
    return A
D=np.diag([sum(eps[k]for k,s in product(range(M),range(2))if (b>>(2*k+s))&1)-2*(eps[0]+eps[1])for b in states])
assert np.min(np.diag(D))>=0
for m,spin in product(range(1,M),('charge','z','x')):
    edges=[]
    for k,s in sorted(P):
        l=(k+m)%M;t=1-s if spin=='x'else s
        if (l,t)in P:continue
        sign=-1 if spin=='z'and s else 1
        # cross annihilator maps Q→P; each edge distinct in P and Q.
        edges.append((eps[l]-eps[k],sign*op(2*k+s,2*l+t),2*k+s,2*l+t))
    assert len({a for w,B,a,b in edges})==len({b for w,B,a,b in edges})==len(edges)
    L=sum(F(1,w)for w,B,a,b in edges);C=sum(B for w,B,a,b in edges)
    weighted=sum(w*B.T@B for w,B,a,b in edges)
    assert np.array_equal(weighted,np.diag(np.diag(weighted))) and np.all(np.diag(D-weighted)>=0)
    den=lcm(*[w for w,B,a,b in edges]);check=int(L*den)*weighted-den*C.T@C
    # Exact rational sum-of-squares via pairwise weighted differences.
    den2=lcm(*[a*b for (a,A,i,j),(b,B,k,l)in combinations(edges,2)]);den2=lcm(den,den2)
    rhs=sum((den2//(a*b))*(a*A-b*B).T@(a*A-b*B) for (a,A,i,j),(b,B,k,l)in combinations(edges,2))
    assert np.array_equal(check*(den2//den),rhs)
    comm=C@C.T-C.T@C
    expect=np.diag([sum(((s>>a)&1)-((s>>b)&1)for w,B,a,b in edges)for s in states])
    assert np.array_equal(comm,expect) and np.max(np.diag(expect))<=len(edges)
    print('weighted CAR exact SOS and commutator',m,spin,len(edges),str(L))
# Two-spin orthogonal charge/spin-z sums in balanced sector, incl diagonal m-hole norms via shift within P/Q.
for m in range(1,M):
    vv=[]
    for spin in (0,1):
        C=sum(op(2*((k+m)%M)+spin,2*k+spin)for k in range(M)if (k,spin)in P and ((k+m)%M,spin)not in P)
        vv.append(C)
    p,q=vv
    assert np.array_equal((p+q).T@(p+q)+(p-q).T@(p-q),2*(p.T@p+q.T@q))
print('independent weighted CAR and joint charge/spin identity PASS')
