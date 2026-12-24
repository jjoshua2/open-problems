"""Exact finite Fock controls for e=f, signed overlap, q-dependent modes, and q=0 exclusion."""
from fractions import Fraction as Q
from itertools import product
import random
rng=random.Random(350635)
def apply(d,a,b):
    if not (d>>b)&1:return None
    s=(-1)**((d&((1<<b)-1)).bit_count());d^=1<<b
    if (d>>a)&1:return None
    s*=(-1)**((d&((1<<a)-1)).bit_count());return d^(1<<a),s
def psd(mat):
    A=[list(r) for r in mat]
    while A:
        d=A[0][0]
        if d<0:return False
        if d==0:
            if any(A[0][i]!=0 for i in range(len(A))):return False
            A=[r[1:] for r in A[1:]]
        else:A=[[A[i][j]-A[i][0]*A[0][j]/d for j in range(1,len(A))] for i in range(1,len(A))]
    return True
M=3
cases=0
for seed in range(24):
    # 2 modes × 2 channels × 3 momenta; integer signed orbitals with exact norm reserve.
    F=[[[Q(rng.randint(-3,3),20) for k in range(M)] for a in range(2)] for i in range(2)]
    G=[[[Q(rng.randint(-5,5),7) for k in range(M)] for a in range(2)] for i in range(2)]
    H=[[[Q(rng.randint(-5,5),7) for k in range(M)] for a in range(2)] for i in range(2)]
    assert all(2*sum(x*x for row in f for x in row)<=1 for f in F)
    wt=(Q(6,5),Q(4,5));gamma=[1/x for x in wt]
    Cg=[sum(gamma[i]*G[i][a][k]**2 for i in range(2) for a in range(2)) for k in range(M)]
    Ch=[sum(gamma[i]*H[i][a][k]**2 for i in range(2) for a in range(2)) for k in range(M)]
    for nu,nd in [(1,1),(2,1),(2,2),(2,0),(1,0)]:
        states=[d for d in range(1<<(2*M)) if (d&7).bit_count()==nu and (d>>M).bit_count()==nd]
        idx={d:i for i,d in enumerate(states)};m=len(states)
        active=[s for s,n in enumerate((nu,nd)) if n>0]
        Mat=[[Q(0) for j in states] for i in states]
        for col,d in enumerate(states):
            Mat[col][col]=sum(Cg[k] if (d>>(k+s*M))&1 else Ch[k] for s in active for k in range(M))
        for q in (-2,-1,1,2):
            c=(Q(3,5),Q(4,5)) if abs(q)==1 else (Q(5,13),-Q(12,13))
            assert sum(x*x for x in c)==1 and sum(wt[i]*c[i]**2 for i in range(2))<=1
            A=[[Q(0) for j in states] for i in states]
            for col,d in enumerate(states):
                for k in range(M):
                    t=k+q
                    if not 0<=t<M:continue
                    K=sum(c[i]*sum(F[i][a][k]*G[i][a][t]+H[i][a][k]*F[i][a][t] for a in range(2)) for i in range(2))
                    for s in active:
                        z=apply(d,t+s*M,k+s*M)
                        if z is not None:
                            dest,sign=z;A[idx[dest]][col]+=sign*K
            for j in range(m):
                for k in range(m):Mat[j][k]-=sum(A[j][l]*A[k][l] for l in range(m))
        assert psd(Mat),(seed,nu,nd)
        cases+=1
print(cases,'exact weighted Fock-space PSD controls passed')
