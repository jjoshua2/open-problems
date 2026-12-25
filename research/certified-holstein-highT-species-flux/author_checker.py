from collections import defaultdict
from fractions import Fraction as F
from itertools import product
L=4
# Exact interacting 4-site Hubbard ring, U=3, t=1, fixed p,q,
# separate seam fugacities zup,zdn. Keep hopping count m distinct from
# diagonal interaction insertions in every trace H^k polynomial.
def hop(s,a,b):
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
                    out=hop(s,b+sig*L,a+sig*L)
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
