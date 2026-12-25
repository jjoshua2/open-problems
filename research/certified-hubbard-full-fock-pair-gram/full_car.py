import sympy as S
from itertools import product
def c(n,i,d=False):
 M=S.zeros(1<<n)
 for b in range(1<<n):
  if (b>>i&1)!=int(d):
   M[b^(1<<i),b]=(-1)**((b&((1<<i)-1)).bit_count())
 return M
def verify(order):
 n=4;C={is_:c(n,m) for m,is_ in enumerate(order)};N={q:M.T*M for q,M in C.items()};I=S.eye(16)
 D=[C[i,1]*C[i,0] for i in range(2)]
 B=C[1,1]*C[0,0]-C[1,0]*C[0,1] # sqrt2 B_s
 X=(D[0]+D[1]).T*B; X=X+X.T
 Y=-B*(D[0]+D[1]).T;Y=Y+Y.T
 T=S.zeros(16);X1=S.zeros(16);Y1=S.zeros(16);H=S.zeros(16);Dswap=S.zeros(16);Mix=S.zeros(16)
 for s in range(2):
  t=C[0,s].T*C[1,s];t=t+t.T
  p=N[0,1-s];q=N[1,1-s]
  T+=t;X1+=(p+q)*t;Y1+=(2*I-p-q)*t
  H+=(I-p)*(I-q)*t
  Dswap+=p*q*t
  Mix+=(p+q-2*p*q)*t
 assert X==X1 and Y==Y1
 assert X==T+Dswap-H and Y==T+H-Dswap and T==H+Dswap+Mix
 d=[N[i,0]*N[i,1] for i in range(2)]
 e=[(I-N[i,0])*(I-N[i,1]) for i in range(2)]
 single=[I-d[i]-e[i] for i in range(2)]
 G=B.T*B/2;Ghole=B*B.T/2
 P=G*single[0]*single[1]
 assert P*P==P and P.trace()==1
 assert G==P+(d[0]*single[1]+single[0]*d[1])/2+d[0]*d[1]
 assert Ghole==P+(e[0]*single[1]+single[0]*e[1])/2+e[0]*e[1]
 # P is true spin-singlet (S^2=0): explicit transverse spin plus Sz.
 sp=[C[i,0].T*C[i,1] for i in range(2)];sz=[(N[i,0]-N[i,1])/2 for i in range(2)]
 SS=sz[0]*sz[1]+(sp[0]*sp[1].T+sp[0].T*sp[1])/2
 assert P==single[0]*single[1]/4-SS
 # two-site signed defect swap norm per row exactly one for defect-single, otherwise zero
 ds=H-Dswap
 for b in range(16):
  expected=(d[0]+e[0])*single[1]+single[0]*(d[1]+e[1])
  assert sum(abs(ds[j,b]) for j in range(16))==expected[b,b]
 # exact pair anti/symmetric difference formula
 assert (D[0]+D[1]).T*(D[0]+D[1])+(D[0]-D[1]).T*(D[0]-D[1])==2*(d[0]+d[1])
 assert (D[0]+D[1])*(D[0]+D[1]).T+(D[0]-D[1])*(D[0]-D[1]).T==2*(e[0]+e[1])
for o in [[(0,0),(0,1),(1,0),(1,1)],[(0,0),(1,0),(0,1),(1,1)],[(1,1),(0,0),(1,0),(0,1)]]:verify(o)
print('Literal full-Fock CAR PASS, all 16 columns in 3 orders; no projected carrier assumption.')
# Independent 2x3 open graph exact full Fock transitions, both signs of defect-swap.
N=6
edges=[(i,i+1) for i in range(N) if i%3!=2]+[(i,i+3) for i in range(3)]
def n(b,i,s):return (b>>(2*i+s))&1
def defect(b,i):return n(b,i,0)==n(b,i,1)
def mask(b):return sum(int(defect(b,i))<<i for i in range(N))
def apply(b,i,j,s):
    p=2*i+s;q=2*j+s
    if n(b,i,s) or not n(b,j,s):return None,0
    sign=(-1)**sum((b>>k)&1 for k in range(min(p,q)+1,max(p,q)))
    return b^(1<<p)^(1<<q),sign
blocks={}
for b in range(1<<(2*N)):
    for i,j in edges:
        for s in range(2):
            if n(b,i,1-s)!=n(b,j,1-s):continue
            for p,q in [(i,j),(j,i)]:
                v,sg=apply(b,p,q,s)
                if not sg:continue
                m,l=mask(b),mask(v)
                assert (m^l)==((1<<i)|(1<<j)) and (m.bit_count()==l.bit_count())
                assert sum(n(v,i,0)*n(v,i,1) for i in range(N))==sum(n(b,i,0)*n(b,i,1) for i in range(N))
                # signed H-Dswap has sign from type on both endpoints; absolute square one
                sg*=1-2*n(b,p,1-s)
                A=blocks.setdefault((m,l),{})
                assert b not in A
                A[b]=(v,sg)
for A in blocks.values():
    assert len({v for v,s in A.values()})==len(A)
print('Independent 2x3 full-Fock defect-swap fibers',len(blocks),'all signed partial permutations PASS')
