import json,sys,math
from fractions import Fraction as F
from functools import lru_cache
D=10**40
def dn(x):return F(x*D//1,D)
def up(x):return -dn(-x)
def I(x):return dn(F(x)),up(F(x))
def add(a,b):return dn(a[0]+b[0]),up(a[1]+b[1])
def neg(a):return -a[1],-a[0]
def mul(a,b):
 q=[x*y for x in a for y in b];return dn(min(q)),up(max(q))
def div(a,b):
 assert b[0]>0
 return mul(a,(1/b[1],1/b[0]))
def arctan(r):
 s=sum((-1)**k*F(1,(2*k+1)*r**(2*k+1)) for k in range(80))
 e=F(1,161*r**161);return s,s+e
p,q=arctan(5);r,s=arctan(239);pi=(dn(16*p-4*s),up(16*q-4*r))
@lru_cache(None)
def cos(r):
 if r==0:return I(1)
 if r==1:return I(-1)
 # Taylor at center plus Lipschitz for exact pi
 a,b=pi;x=r*(a+b)/2;err=r*(b-a)/2
 # quantized recurrence with directed interval, exact alternating remainder
 t=I(1);S=I(1)
 for k in range(1,46):
  t=mul(t,I(-x*x/((2*k-1)*(2*k))))
  S=add(S,t)
 # absolute tail upper by x^92/92!, remainder alternation after 46 terms
 tail=x**92/math.factorial(92)
 return dn(S[0]-tail-err),up(S[1]+tail+err)
@lru_cache(None)
def modes(n,h,bc,anti):
 rr=[F(2*j+1,2*n+1) for j in range(n)] if bc=='O' else [min(F(2*k+anti,n),2-F(2*k+anti,n)) for k in range(n)]
 out=[]
 for r in rr:
  if r==0 and h==1:out.append(I(0));continue
  a,b=cos(r);l=max(0,h*h+1-2*h*b);u=h*h+1-2*h*a
  m=10**20
  out.append((F(math.isqrt(int(l*m*m)),m),F(math.isqrt(int(u*m*m))+1,m)))
 return out
@lru_cache(None)
def expneg(x):
 assert x>=0
 if x>160:return F(0),F(1,D)
 k=0
 while x>F(1,2):x/=2;k+=1
 t=F(1);s=t
 for j in range(1,51):t*=x/j;s+=t
 tail=t*x/51/(1-x/52)
 l,u=dn(1/(s+tail)),up(1/s)
 for _ in range(k):l,u=dn(l*l),up(u*u)
 return l,u
def expi(a):return expneg(a[1])[0],expneg(a[0])[1]
def sumi(seq):
 a=I(0)
 for x in seq:a=add(a,x)
 return a
def sector(m,T,parity,R):
 Z=[];X=[]
 for sg in [1,-1]:
  z=I(1);x=I(0)
  for s in m:
   w=expi((2*s[0]/T,2*s[1]/T));f=add(I(1),mul(I(sg),w))
   x=add(mul(x,f),mul(z,mul(I(2*sg),mul(s,w))))
   z=mul(z,f)
  Z.append(z);X.append(x)
 p=(-1)**parity
 z=mul(I(F(1,2)),add(Z[0],mul(I(p),Z[1])))
 x=mul(I(F(1,2)),add(X[0],mul(I(p),X[1])))
 S=sumi(m);d=add(I(R),neg(S))
 factor=expi((d[0]/T,d[1]/T))
 return mul(z,factor),mul(add(x,mul(d,z)),factor)
def energy(n,h,bc,T):
 m=modes(n,h,bc,1)
 if T==0:return neg(sumi(m))
 if bc=='O':
  u=[]
  for s in m:
   w=expi((2*s[0]/T,2*s[1]/T))
   u.append(mul(neg(s),div(add(I(1),neg(w)),add(I(1),w))))
  return sumi(u)
 o=modes(n,h,bc,0);R=max(sumi(m)[1],sumi(o)[1])
 z,x=sector(m,T,0,R);y,v=sector(o,T,int(h>1),R)
 return add(div(add(x,v),add(z,y)),I(-R))
raw=json.load(sys.stdin)
sc=0
for row in raw['rows']:
 n=row['n'];b=row['b'];h=F(row['h']);bc=row['boundary'];a=h/2;c=1+a*a if a<=1 else 2*a;q=2*min(1,a)**2
 pts=[(F(p['T']),p['E']) for p in row['points']]+[(F(row['thermal_sufficient_1e4'],10000),row['energy_bracket_at_threshold']),(F(row['first_witness_nonpositive_1e4'],10000),row['energy_bracket_at_next'])]
 for T,br in pts:
  l,u=energy(n,h,bc,T);A,B=map(F,br);assert max(A,l)<=min(B,u)
  sc+=1
 E=energy(n,h,bc,pts[-2][0]);assert E[1]+a*(2*n-2*b)+b*c<0
 E=energy(n,h,bc,pts[-1][0]);assert E[0]+a*(2*n-2*b)+b*c>=0
 for p in row['points']:
  l,u=map(F,p['E']);v=max(0,-(u+a*(2*n-2*b)+b*c)/(b*q))
  assert int(v*10**6)==p['negativity_floor'] and math.ceil(2*b*v)==p['min_entangled_bonds']
 print(row['id'],'all9 intervals and strict/next witness PASS')
for z,h,E,N,T in raw['generic_dimer']:
 h=F(h);r=min(F(1),h/z);w=1-r*r;A=(z-1)*w+h*r;t=r*r/(4*A);s=2*t/(1+t*t);c=(1-t*t)/(1+t*t)
 v=-(w+r*r*s)/2-(z-1)*w*c*c/2-h*r*c
 assert v==F(E) and -z*(1+(h/z)**2 if h<=z else 2*h/z)/2-v>0
 delta=-z*(1+(h/z)**2 if h<=z else 2*h/z)/2-v
 assert F(N)==delta/(z*r*r) and F(T)==delta/F(".693148")
for row in raw['open_highfield']:
 n=row['n'];L=math.isqrt(n);b=row['b'];m=row['m'];assert b==2*L*(L-1) and m==n//2
 # alternate matching by horizontal pairs, pair leftover column vertically if odd
 edges=[((i,j),(i,j+1)) for i in range(L) for j in range(0,L-1,2)]
 if L%2:edges += [((i,L-1),(i+1,L-1)) for i in range(0,L-1,2)]
 assert len(edges)==m and len(set(sum(([i,j] for i,j in edges),[])))==2*m
 r=F(1,16);s=2*r/(1+r*r);c=(1-r*r)/(1+r*r);E=-4*(n-2*m)-8*m*c-m*s
 assert E==F(row['trial_Etotal'])
 for T,neg,count in row['points']:
  v=max(0,(-4*n-E-n*F(".693148")*F(T))/(2*b))
  assert int(v*10**6)==neg and math.ceil(2*b*v)==count
print(sc,'thermal intervals; all20 generic and 3 open exact PASS')
