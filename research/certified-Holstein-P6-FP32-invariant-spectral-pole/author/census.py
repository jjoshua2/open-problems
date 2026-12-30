from math import comb
from itertools import combinations
L=6
def hom(d,n):
    if n==1:yield (d,);return
    for k in range(d+1):
        for z in hom(d-k,n-1):yield (k,)+z
M=[sum(1<<i for i in x) for x in combinations(range(6),3)]
P=[tuple((s+j*i)%6 for i in range(6)) for s in range(6) for j in [-1,1]]
def mm(m,p):return sum((m>>i&1)<<p[i] for i in range(6))
def nn(n,p):return tuple(n[p.index(i)] for i in range(6))
A=[]
for d in range(10):
    X=list(hom(d,6));s=sum(sum(mm(m,p)==m for m in M)*sum(nn(n,p)==n for n in X) for p in P)
    assert s%12==0
    A.append(s//12)
    print(d,len(M)*len(X),A[-1],A[-1]-(A[-2] if d else 0))
print('M6 full',sum(A[:7]),'relative',A[6],'shells',A[7:10])
