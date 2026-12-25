from fractions import Fraction as F
from math import comb,isqrt,factorial
from collections import defaultdict
import json,sympy as sp
X=json.load(open('frozen.json'));W=json.load(open('mit-witness.json'))['dual']['d3_M16']
def low(x,S=10**35):return F(x.numerator*S//x.denominator,S)
def up(x,S=10**35):return -low(-x,S)
def root(x):
 m=isqrt(x.numerator*10**70//x.denominator);return F(m,10**35),F(m+1,10**35)
def atan(x,n):
 s=sum((-1)**i*x**(2*i+1)/F(2*i+1) for i in range(n));z=s+(-1)**n*x**(2*n+1)/F(2*n+1);return min(s,z),max(s,z)
a,b=atan(F(1,5),45);c,d=atan(F(1,239),24);p0,p1=16*a-4*d,16*b-4*c
sqrt2lo,sqrt2hi=root(F(2));Klo=8*p0/(3*sqrt2hi);Khi=8*p1/(3*sqrt2lo);K=F(X['K']);M3=F(X['M3'])
assert Klo>Klo*0 and Khi<=K and 5*sqrt2hi<=M3 and F('1.8')**3<Klo
# independent Laurent direct multiplication (not polynomial then conversion)
def mul(a,b):
 c=defaultdict(F)
 for i,x in a.items():
  for j,y in b.items():c[i+j]+=x*y
 return dict(c)
B={0:F(1)}
for a in map(F,['-.987','-.902','-.753','-.582','-.191','.101','.62394']):
 z={-1:F(1,2),0:-a,1:F(1,2)};B=mul(mul(B,z),z)
Q=[B]
for j in range(6):Q.append(mul(Q[-1],{-1:F(-1,2),0:F(1),1:F(-1,2)}))
def tail(b,s,p=6):
 return sum(v*(-1)**k*comb(6,k)*max(F(0),j+3-k-s)**p for j,v in b.items() for k in range(7))/factorial(p)
h=F(1,8);contacts=[F(s)/h for s in ['1.1422','1.871','2.245']]
# independent exact Gauss-Jordan
A=[[sum(c.values()) for c in Q]]+[[tail(c,s,p)for c in Q]for s in contacts for p in (6,5)]
Z=[r+[F(i==0)] for i,r in enumerate(A)]
for k in range(7):
 j=next(i for i in range(k,7) if Z[i][k]);Z[k],Z[j]=Z[j],Z[k]
 v=Z[k][k];Z[k]=[z/v for z in Z[k]]
 for i in range(7):
  if i==k:continue
  v=Z[i][k];Z[i]=[a-v*b for a,b in zip(Z[i],Z[k])]
q=[r[-1] for r in Z];assert [int(x*10**4//1)for x in q]==[561,2443,7655,9544,16007,-7513,29555]
b=defaultdict(F)
for c,z in zip(Q,q):
 for k,v in c.items():b[k]+=v*z
assert sum(b.values())==1 and all(tail(b,s)==0 and tail(b,s,5)==0 for s in contacts)
assert b=={ -k:v for k,v in b.items()}
g0=tail(b,F(0),5)/h
m2=h*h*sum((k*k+F(1,2))*v for k,v in b.items())
rho=F(128959073,80000000);C=g0/rho+F(3,4)*rho*rho*m2
assert C<F('.898334805074170')
# Exact direct -H' over all relevant core polynomial intervals, no dependence on root count heuristics.
x=sp.Symbol('x');smax=F('1.4')/(rho*h)
def R(v):return sp.Rational(v.numerator,v.denominator)
def pval(p,t):return p.eval(R(t))
for j in range(int(smax)+1):
 l=F(j);r=min(F(j+1),smax)
 if l==r:continue
 # -H'= active open-box fifth-power polynomial
 z=sp.Poly(sum(R(v*F((-1)**k*comb(6,k),120))*(n+3-k-x)**5 for n,v in b.items() for k in range(7) if n+3-k>j),x,domain='QQ')
 assert z.degree()>=0 and pval(z,l)>=0 and pval(z,r)>=0
 # Remove endpoint roots with positive factors. Count remaining interior roots.
 for t,sign in [(l,1),(r,-1)]:
  while pval(z,t)==0:z=z.exquo(sp.Poly(sign*(x-R(t)),x,domain='QQ'))
 assert z.count_roots(R(l),R(r))==0 and pval(z,(l+r)/2)>0
assert tail(b,smax)>0
print('Luo-WeI direct Laurent Gauss-Jordan exact, normalized C',float(C),'all core monotonic intervals pass')
def Ulo(r):return 2*tail(b,r/(rho*h))/r
# Original Eriksson MIT coefficient exact; independent incomplete-gamma recurrence H and R.
c=[F(n,d) for n,d in zip(W['c_num'],W['c_den'])];assert sum(c)==1 and len(c)==17
a=F(78302283237,500000000000)
poch=[F(1)]
for j in range(1,len(c)):poch.append(poch[-1]*F(2*j-1,2))
H=[sum(c[j+1:])/poch[j+1] for j in range(len(c)-1)]
Rr=sp.Poly(sum(R(v/poch[j])*x**j for j,v in enumerate(c)),x,domain='QQ')
assert Rr.eval(0)>0 and Rr.count_roots(0,R(F('1.4')**2/(4*a)))==0
S1=sum((2*j+1)*v for j,v in enumerate(c));C2=c[0]/(2*root(p0*a)[0])+3*a*S1/2
assert C2<=F('.898347171162827')
def erfc_lower(z):
 # alternate 50-term exact partial sum and integral tail
 s=sum((-1)**i*z**(2*i+1)/F(factorial(i)*(2*i+1)) for i in range(50))
 return 1-2*(s+z**101/F(factorial(50)*101))/root(p0)[0]
def exp_interval(z):
 s=sum(z**j/F(factorial(j)) for j in range(64));tail=z**64/F(factorial(64))/(1-z/F(65))
 return 1/(s+tail),1/s
def UAlo(r):
 y=r*r/(4*a);l,u=root(y);P=sum(v*y**j for j,v in enumerate(H));el,eh=exp_interval(y);v=min(e*s*P/k for e in (el,eh)for s in (l,u)for k in (root(p0)[0],root(p1)[1]))
 return (erfc_lower(u)+v)/r
cstar=F('.895929255149')
cores={}
for row in X['rows']:
 alpha=F(row['alpha']);B=F(row['B'])
 if alpha not in cores:
  l1,l2=Ulo(alpha),UAlo(alpha);assert min(l1,l2)>0
  assert min(2*(C-cstar)/l1,2*(C2-cstar)/l2)<=B
  cores[alpha]=B
 else:assert cores[alpha]==B
print('24 independent dual core endpoints all valid; Ericksson monotonic and C verified')
n=0
for z in X['rows']:
 r,b=F(z['R']),F(z['alpha']);B=cores[b];assert B<=1 and b<r
 # Exact combinatorial inequalities using frozen directed constants.
 for m,v in enumerate(z['G'],1):assert F(v)==max(0,low(1-B-m*K/r**3,10**12))
 assert F(z['mean'])==max(0,low(r**3/K-1-B,10**12))
 assert F(z['var'])==max(0,low((r**3*(1-B)-M3)/(r**3-b**3),10**12))
 # Independent tighter ball lens / cubic integral directed calculation verifies conservative gauge.
 s=root(r*r/2)[1];v0=s**3;va=(4*s+b)*(2*s-b)**2*(1-b*b/(r*r))/16
 target=max(0,(2*(r**3/(5*sqrt2hi)-1)-v0*B)/va)
 assert 0<=F(z['gauge'])<=target
 if r<=F('1.8'):assert all(F(g)==0 for g in z['G']) and F(z['mean'])==F(z['var'])==F(z['gauge'])==0
 n+=1
assert n==312 and len(cores)==24
print('all312 outer/core tag, Caro-Wei mean, variable radius and pair-gauge exact endpoints verified; 1.75,1.80 nonwins')
# Explicit finite-dimensional geometric identities: integrated f=density independent.
# 4pi int_0^{r/sqrt2} [t²−2t^4/r²]dt = 4pi r³/(15sqrt2).
# Check weighted variance identity for many rational center configurations, including zeros/duplicates omitted.
points=[(0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,1,1),(2,1,0)]
def dist2(a,b):return sum((x-y)**2 for x,y in zip(a,b))
r2=[min(dist2(p,q) for q in points if p!=q) for p in points]
for i in range(-2,5):
 for j in range(-2,5):
  for k in range(-2,5):
   y=tuple(F(v,3) for v in (i,j,k));active=[(p,F(1,r))for p,r in zip(points,r2)if 2*dist2(p,y)<r]
   if not active:continue
   val=sum(1-2*w*dist2(p,y) for p,w in active);assert val<=1
print('literal rational variable-radius geometry control PASS')
