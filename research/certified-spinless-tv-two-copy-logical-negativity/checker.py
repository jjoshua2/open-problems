from fractions import Fraction as F
from itertools import combinations
import sympy as S
import random,json
# exact symbolic projected density by CAR mode permutation
def bits(n):return [tuple((i>>j)&1 for j in range(n-1,-1,-1)) for i in range(2**n)]
def reorder(b,order):
    # permutation order lists old indices in new mode order
    assert sorted(order)==list(range(len(b)))
    sign=(-1)**sum(b[order[i]]*b[order[j]] for i in range(len(b)) for j in range(i+1,len(b)) if order[i]>order[j])
    return tuple(b[i] for i in order),sign
a,b,c,d,z,w=S.symbols('a b c d z w')
rho=S.Matrix([[a,0,0,0],[0,b,z,0],[0,w,c,0],[0,0,0,d]])
r=S.kronecker_product(rho,rho)
# Each site's two local copy modes; fixed occupancy one per site.
logical=[(1,0,1,0),(1,0,0,1),(0,1,1,0),(0,1,0,1)]
out=S.zeros(4)
for i,bi in enumerate(bits(4)):
    pi,si=reorder(bi,[0,2,1,3])
    if pi not in logical:continue
    for j,bj in enumerate(bits(4)):
        pj,sj=reorder(bj,[0,2,1,3])
        if pj in logical:out[logical.index(pi),logical.index(pj)]=si*sj*r[i,j]
assert out==S.Matrix([[a*d,0,0,0],[0,b*c,-z*w,0],[0,-z*w,b*c,0],[0,0,0,a*d]])
PT=S.zeros(4)
for i,j in [(i,j) for i in range(4) for j in range(4)]:
    PT[2*(i//2)+j%2,2*(j//2)+i%2]=out[i,j]
assert PT==S.Matrix([[a*d,0,0,-z*w],[0,b*c,0,0],[0,0,b*c,0],[-z*w,0,0,a*d]])
assert S.expand(out.trace()-2*(a*d+b*c))==0
# Check fixed-occupancy logical qubit number-preserving operators on literal fermion modes.
def ccol(n,mode,ket,dag=False):
    if ket[mode]==int(dag): # annihilation requires1; creation0
        return None,0
    out=list(ket);out[mode]^=1
    return tuple(out),(-1)**sum(ket[:mode])
def hop(n,i,j,ket):
    k,s=ccol(n,j,ket)
    if not s:return None,0
    l,t=ccol(n,i,k,True)
    return l,s*t
# sign condition corrected: dag=False gives test bit==0 => cannot, dag=True gives test bit==1 => cannot
for i,k in enumerate(logical):
    for p,q,target in [(0,1,i^2),(2,3,i^1)]:
        v=[]
        for u,w0 in [(p,q),(q,p)]:
            k2,s=hop(4,u,w0,k)
            if s:v.append((k2,s))
        assert v==[(logical[target],1)]
# Spectator embedding: independently generated fixed N, complex integral amplitudes on 4 modes,
# nonadjacent A and B in global order 0,3 and 2 spectator modes. Restrict to CAR reordered local.
rng=random.Random(911)
def basisN(n):return [tuple(int(i in s) for i in range(4)) for s in combinations(range(4),n)]
def reduce(v,order,nlocal):
    D=S.zeros(2**nlocal);loc=bits(nlocal)
    W={}
    for k,c in v.items():
        p,s=reorder(k,order);W[p]=s*c
    for p,c in W.items():
        for q,d in W.items():
            if p[nlocal:]==q[nlocal:]:D[loc.index(p[:nlocal]),loc.index(q[:nlocal])]+=c*S.conjugate(d)
    return D
for trial in range(12):
    basis=basisN(1+trial%3)
    v={k:rng.randrange(-3,4)+S.I*rng.randrange(-3,4) for k in basis}
    v2={k:rng.randrange(-3,4)+S.I*rng.randrange(-3,4) for k in basis} if trial%2 else v
    D1=reduce(v,[0,3,1,2],2);D2=reduce(v2,[0,3,1,2],2)
    W={k+l:c*d for k,c in v.items() for l,d in v2.items()}
    # original copy-major full Fock order, site-major local first and spectators last
    full=reduce(W,[0,4,3,7,1,2,5,6],4)
    direct=S.zeros(4)
    for i,k in enumerate(logical):
        for j,l in enumerate(logical):direct[i,j]=S.expand(full[bits(4).index(k),bits(4).index(l)])
    loc=S.kronecker_product(D1,D2)
    alt=S.zeros(4)
    for i,k in enumerate(bits(4)):
        p,s=reorder(k,[0,2,1,3])
        if p not in logical:continue
        for j,l in enumerate(bits(4)):
            q,t=reorder(l,[0,2,1,3])
            if q in logical:alt[logical.index(p),logical.index(q)]=S.expand(s*t*loc[i,j])
    assert direct==alt
# PPT threshold and weighted negativity algebra identity: if nu>0, |z|²=(a+nu)(d+nu).
nu=S.Symbol('nu')
assert S.expand((a+nu)*(d+nu)-a*d-nu*(a+d)-nu**2)==0
# Product |00> and |psi>, correlated mixture with identical local marginals but no success.
psi=S.Matrix([0,1,1,0])/S.sqrt(2);vac=S.Matrix([1,0,0,0]);p=psi*psi.T;v=vac*vac.T
corr=(S.kronecker_product(p,v)+S.kronecker_product(v,p))/2
assert all(corr[i,i]==0 for i,k in enumerate(bits(4)) if reorder(k,[0,2,1,3])[0] in logical)
m=(p+v)/2
assert m[1,2]**2>m[0,0]*m[3,3] # marginal NPT, independence essential
# Ground/thermal source exact previously certified lower means.
V1=(2*F('0.46031047701')-F('0.791053391'))/4
assert V1==F('.032391890755')
G={1:V1,2:F('145573223/2000000000'),4:F('21076736471/450000000000')}
Ts={1:{'9/100':V1-F('0.658')*F('9/100')/2,'1/10':F(0)},2:{'2/5':F('13973223/2000000000'),'11/25':F('813223/2000000000'),'9/20':F(0)},4:{'6/25':F('55314469/100000000000'),'243/1000':F('5964469/100000000000'),'61/250':F(0)}}
def result(V,T,n):
    M=128;B=n*n;c=2*M*n
    return dict(V=V,T=T,nu_lower=str(n),weighted_logical_neg_lower=str(B),success_lower=str(2*B),positive_bonds=(c.numerator+c.denominator-1)//c.denominator,strict=n>0)
rows=[]
for V in G:
    rows.append(result(V,'0',G[V]))
    for T,n in Ts[V].items():rows.append(result(V,T,n))
print(json.dumps(rows,indent=2))
