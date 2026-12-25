import sympy as s
from itertools import product
lam,aa,bb,cc,t=s.symbols('lambda la lb lc t',real=True)
# full spinful CAR spin-major and independent site-major
def verify(order):
 N=16
 def ann(m):
  A=s.zeros(N)
  for i in range(N):
   if i>>m&1:A[i^(1<<m),i]=(-1)**((i&((1<<m)-1)).bit_count())
  return A
 C={x:ann(i) for i,x in enumerate(order)}
 n={x:A.T*A for x,A in C.items()}
 q=[]
 for i in range(N):
  z=0
  for site in (0,1):
   u=n[site,0][i,i];v=n[site,1][i,i]
   z+=[aa,bb,cc][int(u+v)]
  q.append(z)
 L=s.zeros(N)
 for sig in (0,1):
  A=C[0,sig].T*C[1,sig];L+=A+A.T
 A=s.diag(*q)+lam*L
 for u,v in product(range(3),repeat=2):
  ids=[i for i in range(N) if n[0,0][i,i]+n[1,0][i,i]==u and n[0,1][i,i]+n[1,1][i,i]==v]
  assert all(A[i,j]==0 for i in ids for j in range(N) if j not in ids)
  S=A.extract(ids,ids);cp=S.charpoly();poly=s.expand(cp.as_expr().subs(cp.gen,t))
  if (u,v)==(0,0):r=t-2*aa
  elif (u,v)==(2,2):r=t-2*cc
  elif (u,v) in [(1,0),(0,1)]:r=(t-aa-bb)**2-lam**2
  elif (u,v) in [(2,1),(1,2)]:r=(t-cc-bb)**2-lam**2
  elif (u,v) in [(2,0),(0,2)]:r=t-2*bb
  else:r=(t-aa-cc)*(t-2*bb)*((t-aa-cc)*(t-2*bb)-4*lam**2)
  assert s.expand(poly-r)==0,(u,v,poly,r)
for order in [[(0,0),(0,1),(1,0),(1,1)],[(0,0),(1,0),(0,1),(1,1)],[(1,1),(0,0),(0,1),(1,0)]]:verify(order)
# λ=0 product generating polynomial, free η=0 factorization
x,y,w,j=s.symbols('x y w j')
P=1+2*j*(x+y)+x*x+y*y+(2*w+2)*x*y+2*w*j*(x*x*y+x*y*y)+w*w*x*x*y*y
assert s.expand(P.subs(j,1)-(1+x+y+w*x*y)**2)==0
Pfree=1+2*j*(x+y)+x*x+y*y+4*j*j*x*y+2*j*(x*x*y+x*y*y)+x*x*y*y
assert s.expand(Pfree-(1+2*j*x+x*x)*(1+2*j*y+y*y))==0
print('full Fock CAR 16x16, all nine (up,down) characteristic polynomials in 3 orders PASS; zero hopping and eta0 generating controls PASS')

from fractions import Fraction as F
# exact finite multivariate coefficient literal trace on one/two dimers and monomer controls
def verify_coeff(N,matching,r,w):
    D=1<<(2*N);I=s.eye(D)
    def ann(m):
        A=s.zeros(D)
        for i in range(D):
            if i>>m&1:A[i^(1<<m),i]=(-1)**((i&((1<<m)-1)).bit_count())
        return A
    c=[ann(i)for i in range(2*N)];n=[a.T*a for a in c]
    O=I;x,y=s.symbols('x y');P=1
    cosh=s.Rational((r+1/r)/2);sinh=s.Rational((r-1/r)/2)
    assert r==1 or w==1 # exact commuting controls only
    for i,j in matching:
        for sig in (0,1):
            A=c[2*i+sig].T*c[2*j+sig];L=A+A.T
            O=O*(I+(cosh-1)*L**2+sinh*L)
        if w==1:
            P*= (1+2*cosh*x+x*x)*(1+2*cosh*y+y*y)
        else:
            # λ=0, onsite weights
            P*=(1+x+y+s.Rational(w)*x*y)**2
    if w!=1:
        for i in range(N):O=O*(I+s.Rational(w-1)*n[2*i]*n[2*i+1])
    P*=(1+x+y+s.Rational(w)*x*y)**(N-2*len(matching));P=s.Poly(s.expand(P),x,y)
    for u,v in product(range(N+1),repeat=2):
        tr=sum(O[b,b]for b in range(D)if sum((b>>(2*i))&1 for i in range(N))==u and sum((b>>(2*i+1))&1 for i in range(N))==v)
        assert tr==P.coeff_monomial(x**u*y**v)
verify_coeff(3,[(0,2)],F(3,2),F(1));verify_coeff(3,[(0,2)],F(1),F(1,4))
print('literal multivariate fixed species trace PASS all16 sectors (3-site one dimer + monomer, commuting limits)')
