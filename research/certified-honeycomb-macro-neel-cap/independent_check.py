from collections import Counter,defaultdict
from itertools import combinations
from fractions import Fraction as F
import numpy as np
for X,Y in [(3,3),(4,5),(6,6),(12,12)]:
    for sign in [-1,1]:
        triangles=[]
        for x in range(X):
            for y in range(Y):
                triangles.append(tuple(sorted([x*Y+y,((x+sign)%X)*Y+y,x*Y+(y+sign)%Y])))
        edges=Counter(e for T in triangles for e in combinations(T,2))
        counts=Counter(v for T in triangles for v in T)
        assert set(edges.values())=={1} and set(counts.values())=={3}
        assert set(Counter(v for e in edges for v in e).values())=={6}
        print("literal opposite-sublattice star triangles",X,Y,sign,len(edges),len(triangles))
        if X==Y==3 and sign==1:
            for w in range(512):
                lhs=defaultdict(int);rhs=defaultdict(int)
                lhs[w]=9*w.bit_count()-len(edges)
                for i,j in edges:
                    wp=w^((1<<i)|(1<<j)) if ((w>>i)^(w>>j))&1 else w
                    lhs[wp]+=1
                    rhs[w]+=2*((w>>i)&1)*((w>>j)&1)
                for T in triangles:
                    for i in T:
                        if w>>i&1:
                            u=w^(1<<i)
                            for j in T:
                                if not u>>j&1:rhs[u^(1<<j)]+=1
                assert all(lhs[k]==rhs[k] for k in lhs.keys()|rhs.keys())
            print("512 direct integer columns, swap versus triangle Gram PASS")
n=6;d=1<<n
I=np.eye(d,dtype=np.int64)
# 2S_tot^2=3n/2 I+ sum sigma_i dot sigma_j = (3n/2 - n(n-1)/2)I+2 sum swap
C=(3*n//2-n*(n-1)//2)*I
for i,j in combinations(range(n),2):
    for w in range(d):
        wp=w^((1<<i)|(1<<j)) if ((w>>i)^(w>>j))&1 else w
        C[wp,w]+=2
e=[0,4,12,24];P=[]
for a in e:
    p=I.copy()
    for b in e:
        if a!=b:p=p@(C-b*I)
    assert np.any(p)
    P.append(p)
assert not np.any(np.linalg.matrix_power(C,4)-40*np.linalg.matrix_power(C,3)+432*C@C-1152*C) # polynomial x(x-4)(x-12)(x-24)
for i in range(n):
    for kind in ['z','+','-']:
        B=np.zeros_like(I)
        for w in range(d):
            if kind=='z':B[w,w]=1-2*((w>>i)&1)
            elif ((w>>i)&1)==(kind=='+'):B[w^(1<<i),w]=1
        for a in range(4):
            for b in range(4):
                if abs(a-b)>1:assert not np.any(P[a]@B@P[b])
print("six-spin independent integer Casimir selection all sites Z,+,- PASS")
L=F(-5539377,10**7)
for J,U in [(F(1,4),F(-426719952,10**9)),(F(3,10),F(-416295983,10**9)),(F(3,10),F(-417390351,10**9))]:
    a=(U-L+3*J/2)/(9*J/2)
    assert 0<a<F(1,2)
    assert a*a<a/2<F(1,4)
    print(J,U,a,a*a,1-4*a*a)
    # exact two-point distribution shows why mean alone cannot imply square of mean
    assert 2*a*F(1,2)==a and 2*a*F(1,4)>a*a
print("PASS rational cap and negative control")
