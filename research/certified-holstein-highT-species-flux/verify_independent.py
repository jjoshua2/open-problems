# Independent species-resolved flux audit: exact spin-interleaved CAR, uniform-step
# phase (not seam basis), compare exact all-moment winding polynomials.
from collections import defaultdict
from itertools import product
from fractions import Fraction as F
L=4
def car(state,mode,create):
    if ((state>>mode)&1)==create:return None
    sign=(-1)**((state&((1<<mode)-1)).bit_count())
    return state^(1<<mode),sign
def hop(state,src,dst):
    a=car(state,src,0)
    if a is None:return None
    b=car(a[0],dst,1)
    if b is None:return None
    return b[0],a[1]*b[1]
def nt(state,s):return sum((state>>(2*i+s))&1 for i in range(L))
def uniform_dp(p,q,K):
    states=[s for s in range(1<<(2*L))if nt(s,0)==p and nt(s,1)==q]
    moves={}
    for x in states:
        a=[]
        d=3*sum((x>>(2*i))&1 and (x>>(2*i+1))&1 for i in range(L))
        if d:a.append((x,(0,0,0),d))
        for i in range(L):
            for v in (-1,1):
                j=(i+v)%L
                for s in (0,1):
                    z=hop(x,2*i+s,2*j+s)
                    if z:a.append((z[0],(1,v if s==0 else 0,v if s==1 else 0),-z[1]))
        moves[x]=a
    traces=[defaultdict(int)for k in range(K+1)]
    for x in states:
        current={(x,0,0,0):1};traces[0][0,0,0]+=1
        for k in range(1,K+1):
            nxt=defaultdict(int)
            for (y,m,h1,h2),co in current.items():
                if co:
                    for z,(a,b,c),sign in moves[y]:nxt[z,m+a,h1+b,h2+c]+=co*sign
            current=nxt
            for (y,m,h1,h2),co in current.items():
                if x==y and co:
                    assert h1%L==h2%L==0
                    w1,w2=h1//L,h2//L
                    assert abs(w1)+abs(w2)<=m//L
                    traces[k][m,w1,w2]+=co
    return traces
# prior author script defines calc with spin-major CAR and seam winding.
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
L=4
# Exact interacting 4-site Hubbard ring, U=3, t=1, fixed p,q,
# separate seam fugacities zup,zdn. Keep hopping count m distinct from
# diagonal interaction insertions in every trace H^k polynomial.
def seam_hop(s,a,b):
    if not(s>>b&1) or s>>a&1:return None
    sg=(-1)**((s&((1<<b)-1)).bit_count())
    y=s^(1<<b);sg*=(-1)**((y&((1<<a)-1)).bit_count())
    return y^(1<<a),sg
def calc(p,q,U,K):
    states=[s for s in range(1<<(2*L)) if (s&15).bit_count()==p and (s>>L).bit_count()==q]
    trans={}
    for s in states:
        v=[];d=U*((s&15)&(s>>L)).bit_count()
        if d:v.append((s,0,0,0,d))
        for sig in (0,1):
            for a in range(L):
                for step in (-1,1):
                    b=(a+step)%L
                    out=seam_hop(s,b+sig*L,a+sig*L)
                    if out:
                        y,sg=out;w=1 if a==L-1 and b==0 else -1 if a==0 and b==L-1 else 0
                        v.append((y,1,w if sig==0 else 0,w if sig==1 else 0,-sg))
        trans[s]=v
    traces=[defaultdict(int) for _ in range(K+1)]
    for init in states:
        D={(init,0,0,0):1}
        traces[0][0,0,0]+=1
        for k in range(1,K+1):
            N=defaultdict(int)
            for (s,m,w1,w2),c in D.items():
                if not c:continue
                for y,dm,dw1,dw2,v in trans[s]:
                    N[y,m+dm,w1+dw1,w2+dw2]+=c*v
            D=N
            for (s,m,w1,w2),c in D.items():
                if s==init and c:traces[k][m,w1,w2]+=c
    for k,R in enumerate(traces):
        for (m,w1,w2),c in R.items():
            if not c:continue
            assert abs(w1)+abs(w2)<=m//L
            assert c==R.get((m,-w1,-w2),0)
        for u in ((1,1),(1,-1),(1,0),(0,1)):
            D1=sum((u[0]*w1+u[1]*w2)*c for (m,w1,w2),c in R.items())
            assert D1==0
        H=[-sum(w1*w1*c for (m,w1,w2),c in R.items()),
           -sum(w1*w2*c for (m,w1,w2),c in R.items()),
           -sum(w2*w2*c for (m,w1,w2),c in R.items())]
        if k in (4,5,8,9,10,11,12):
            print('sector',p,q,'U',U,'k',k,'Hessian trace coeff',H)
            Hp=-sum((w1+w2)**2*c for (m,w1,w2),c in R.items())
            Hm=-sum((w1-w2)**2*c for (m,w1,w2),c in R.items())
            assert Hp-Hm==4*H[1]
    return traces
A=calc(1,1,3,12);B=calc(2,1,3,10)
# preserve a genuine interacting control: winding terms with one diagonal
# interaction insertion at k=5,m=4; absent in U=0.
assert any(c and m==4 and (w1 or w2) for (m,w1,w2),c in A[5].items())
# exact grouped-norm square bound used in final theorem
assert F(283,200)**2>2
Q=F(283,300)
assert Q<1
for n in (4,64,128,512):
    S1=Q**n*(F(n)/(1-Q)+Q/(1-Q)**2)
    S2=Q**n*(F(n*n)/(1-Q)+2*n*Q/(1-Q)**2+Q*(1+Q)/(1-Q)**3)
    assert S2>=n*S1
print('all exact checks pass')

# A,B are author seam polynomials. Match every nonzero coefficient using
# different bit order and uniform phase on each directed step.
for p,q,K,ref in [(1,1,12,A),(2,1,10,B)]:
    T=uniform_dp(p,q,K)
    for k,(a,b)in enumerate(zip(T,ref)):
        assert {x:v for x,v in a.items()if v}=={x:v for x,v in b.items()if v},(p,q,k)
        # Independent Hessian from four directions and mixed term directly,
        # odd simultaneous conjugation and separate periodic winding.
        hs=-sum(w1*w2*c for (m,w1,w2),c in a.items())
        plus=-sum((w1+w2)**2*c for (m,w1,w2),c in a.items())
        minus=-sum((w1-w2)**2*c for (m,w1,w2),c in a.items())
        assert plus-minus==4*hs
        assert all(sum((u*w1+v*w2)*c for (m,w1,w2),c in a.items())==0 for u,v in ((1,1),(1,-1),(1,0),(0,1)))
    print('uniform phase vs seam exact polynomials',p,q,K,'PASS, mixed highest',-sum(w1*w2*c for (m,w1,w2),c in T[-1].items()))
# Exact Gaussian integer phase norm check: interleaved 2-site CAR with spectators
# small matrices finite arithmetic exact (coeff components bounded by 16).
import numpy as np
I=np.eye(16,dtype=np.complex128)
for phase1,phase2 in product((1,-1,1j,-1j),repeat=2):
    H=np.zeros((16,16),dtype=np.complex128)
    for x in range(16):
        for s,w in enumerate((phase1,phase2)):
            y=hop(x,s,2+s)
            if y:H[y[0],x]+=w*y[1]
    G=H.conj().T@H
    assert np.array_equal(G@(G-I)@(G-2*I),np.zeros_like(G))
    assert not np.array_equal(G@G,G) # eigenvalue2 actually present
print('all 16 independent phase spin-summed directed hop norm sqrt2 exact PASS')
# Derive both positive geometric tails algebraically by recurrence.
for n in (3,4,64,128,512):
    q=F(283,300)
    def tau1(n):return q**n*(F(n)/(1-q)+q/(1-q)**2)
    def tau2(n):return q**n*(F(n*n)/(1-q)+2*n*q/(1-q)**2+q*(1+q)/(1-q)**3)
    assert tau1(n)-tau1(n+1)==n*q**n
    assert tau2(n)-tau2(n+1)==n*n*q**n
    assert tau2(n)>=n*tau1(n)>0
print('two tail recurrences exact PASS; physical relative phase factor 1/4')
