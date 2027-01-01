"""Target-free analytical structure and generic arithmetic only; no H matrix/solver."""
from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
from math import comb
import json
def need(c,m):
    if not c:raise ValueError(m)
G=tuple(product(range(4),repeat=2))
def trans(s,g):return 4*((s//4+g[0])%4)+(s%4+g[1])%4
def sign_for(a):
    return -1 if sum(x>y for i,x in enumerate(a) for y in a[i+1:])%2 else 1
def action(word,g):
    x=[trans(i,g) for i in word]
    return tuple(sorted(x)),sign_for(x)
def phase(g,k):return (g[0]*k[0]+g[1]*k[1])%4
def census(N):
    unseen=set(combinations(range(16),N));sizes=Counter();ranks=Counter();short=[];n_reps=0;tests=0
    while unseen:
        w=min(unseen);n_reps+=1
        acted={g:action(w,g) for g in G}
        words={z for z,s in acted.values()}
        stab={g:s for g,(z,s) in acted.items() if z==w}
        need(len(words)*len(stab)==16,'orbit stabilizer')
        unseen-=words;sizes[len(words)]+=1
        if len(stab)>1:short.append((w,sorted((g,s) for g,s in stab.items())))
        for k in G:
            allowed=all(phase(g,k)==(0 if s==1 else 2) for g,s in stab.items())
            # exact phase and sign per distinct-mask coset, not a Hamiltonian
            by={}
            for g,(z,s) in acted.items():
                ph=(-phase(g,k)+(0 if s==1 else 2))%4
                by.setdefault(z,[]).append(ph)
            if allowed:
                need(all(len(set(p))==1 for p in by.values()),'allowed phase consistency')
                ranks[k]+=1
            else:
                # projector gives 0 independently per physical occupation mask
                need(all((p.count(0)-p.count(2),p.count(1)-p.count(3))==(0,0) for p in by.values()),'obstructed projector cancellation')
            tests+=1
    return dict(N=N,orbit_sizes=dict(sizes),reps=n_reps,rank_list=[ranks[k] for k in G],rank_sum=sum(ranks.values()),short_stabilizers=short,projector_checks=tests)
a,b=census(2),census(3)
need(a['orbit_sizes']=={8:3,16:6} and Counter(a['rank_list'])=={6:4,8:12} and a['rank_sum']==120,'N2 structure')
need(all(z[1][0][1]==1 and z[1][1][1]==-1 for z in a['short_stabilizers']),'N2 fermionic stabilizer')
need(b['orbit_sizes']=={16:35} and b['rank_list']==[35]*16 and b['rank_sum']==560,'N3 structure')
# Combinatorial counts only; not actual H rows.
counts={N:{'masks':comb(16,N),'directed_hops':64*comb(14,N-1),'occupied_edge_events':32*comb(14,N-2),'group_products':comb(16,N)*16**2,'covariance_count':64*comb(14,N-1)*16} for N in (2,3)}
# Generic exact complex arithmetic for an invented weighted pencil.
def z(x):return (F(x),F(0))
def add(a,b):return(a[0]+b[0],a[1]+b[1])
def neg(a):return(-a[0],-a[1])
def sub(a,b):return add(a,neg(b))
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def conj(a):return(a[0],-a[1])
def div(a,b):
    den=b[0]**2+b[1]**2;return (a[0]*b[0]/den+a[1]*b[1]/den,a[1]*b[0]/den-a[0]*b[1]/den)
def scalar(a,k):return mul(a,z(k))
def LDL(M):
    n=len(M);L=[[z(int(i==j)) for j in range(n)] for i in range(n)];d=[]
    for j in range(n):
        p=M[j][j]
        for k in range(j):p=sub(p,scalar(mul(L[j][k],conj(L[j][k])),d[k]))
        need(p[1]==0 and p[0]>0,'not positive definite');d.append(p[0])
        for i in range(j+1,n):
            t=M[i][j]
            for k in range(j):t=sub(t,scalar(mul(L[i][k],conj(L[j][k])),d[k]))
            L[i][j]=div(t,z(d[j]))
    for i in range(n):
        for j in range(n):
            x=z(0)
            for k in range(min(i,j)+1):x=add(x,scalar(mul(L[i][k],conj(L[j][k])),d[k]))
            need(x==M[i][j],'exact reconstruction')
    return d
def expectation(A,g,q):
    h,n=z(0),F(0)
    for i,v in enumerate(q):
        n+=g[i]*(v[0]**2+v[1]**2)
        for j,w in enumerate(q):h=add(h,mul(mul(conj(v),A[i][j]),w))
    need(h[1]==0 and n>0,'Rayleigh reality norm')
    return h[0]/n,n
# Arbitrary 3x3 Gaussian integer A and weighted Gram; not actual tV H.
A=[[z(-2),(F(1),F(2)),z(1)],[(F(1),F(-2)),z(3),(F(0),F(1))],[z(1),(F(0),F(-1)),z(5)]];g=[2,4,8];L=F(-3)
M=[[sub(A[i][j],z(L*g[i] if i==j else 0)) for j in range(3)] for i in range(3)]
piv=LDL(M);u,n=expectation(A,g,[(F(4),F(0)),(F(-1),F(1)),z(2)])
need(u>L,'generic bracket')
try:LDL([[z(0),z(1)],[z(1),z(0)]])
except ValueError:pass
else:raise ValueError('indefinite accepted')
# Exact binary64 cut floor, including signs and integer boundaries.
def raw(x):return F(*x.as_integer_ratio())
def cut(x):return F((raw(x)*10**9).__floor__()-10,10**9)
for x in (-3.,-3.00000000001,-.000000001,0.,.000000001,3.,3.00000000001):
    need(F(1,10**8)<=raw(x)-cut(x)<F(11,10**9),'exact lower rounding')
def rnd(x):return round(raw(x)*10**12)
need(round(F(-1,2))==round(F(1,2))==0 and round(F(3,2))==2 and round(F(-3,2))==-2,'ties even')
# Inherited endpoint check and PH algebra only (no new E2/E3 arithmetic).
e4l,e4u=F('-6.024374478504'),F('-6.024374478503');e8l,e8u=F('-1.057894059911091'),F('-1.057894059911090')
mu=((e8l-e4u)/4,(e8u-e4l)/4)
need(mu==(F('1.24162010464797725'),F('1.2416201046482275')),'prior crossing')
E6=F('-1.815449248229');E5=F('-4.052055274411')
ex5=E5-F(3,4)*e4u;ex6=E6-F(1,2)*e4u;ex7=F(7,6)*E6-F(1,4)*e4u-F(3,4)*e8u
need(min(ex5,ex6,ex7)>0,'inherited skipped sectors')
# Generic monotone hull signs and PH slope inversion, no target charges.
E={0:F(0),1:F(-3),2:F(-4),3:F(-5),4:F(-8)}
def O(i,j,k):return (k-i)*E[j]-(k-j)*E[i]-(j-i)*E[k]
need(O(0,1,2)<0 and O(1,2,4)>0,'generic strict orientations')
need((40-F(2))<(40-F(1)),'PH reversed slopes')
print(json.dumps(dict(census=[a,b],counts=counts,generic_pivots=list(map(str,piv)),generic_Rayleigh=str(u),generic_norm=str(n),
   inherited_crossing=list(map(str,mu)),inherited_exclusion_margins=list(map(str,[ex5,ex6,ex7])),scope='structure/old exact endpoints/generic only'),sort_keys=True,indent=2))
