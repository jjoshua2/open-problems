import sympy as S
from itertools import product
a,b,c,t,s=S.symbols('a b c t s')
# balanced local q0=a,q↑=q↓=b,q2=c.
q=[a,b,b,c]
# literal bit CAR, site-major spin-orbital order
def ann(i):
 M=S.zeros(16)
 for k in range(16):
  if k>>i&1:M[k^(1<<i),k]=(-1)**((k&((1<<i)-1)).bit_count())
 return M
I=S.eye(16);C=[ann(i) for i in range(4)]
L=[]
for sig in range(2):
 v=C[sig].T*C[sig+2]
 L.append(v+v.T)
assert L[0]*L[1]==L[1]*L[0]
assert all(v**3==v for v in L)
Z=(I+s*L[0]+t*L[0]**2)*(I+s*L[1]+t*L[1]**2)
trace=S.expand(sum(q[k&3]*q[k>>2]*Z[k,k] for k in range(16)))
base=a+2*b+c;r=b+c
want=S.expand(base**2+4*r*(base-r)*t+2*(a*c+b*b)*t*t)
assert S.expand(trace-want)==0
assert S.expand(trace.subs(a,1-2*b-c)-(1+4*(b+c)*(1-b-c)*t+2*((1-2*b-c)*c+b*b)*t*t))==0
# four matchings on each compatible even simple torus, every vertex once in each, each bond once total
for Lx,Ly in [(4,4),(4,6),(8,8),(6,10)]:
 edges=[];ms=[]
 for axis,p in product(range(2),repeat=2):
  e=[]
  for i,j in product(range(Lx),range(Ly)):
   if (i,j)[axis]%2!=p:continue
   a=i*Ly+j;b=((i+1)%Lx)*Ly+j if axis==0 else i*Ly+(j+1)%Ly
   e.append(tuple(sorted((a,b))))
  assert sorted(v for p in e for v in p)==list(range(Lx*Ly));ms.append(e);edges+=e
 assert len(edges)==2*Lx*Ly==len(set(edges))
print('symbolic 16x16 literal full-Fock MGF exact, four matchings all sites once and all NN edges once')
