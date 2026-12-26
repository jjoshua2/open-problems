from fractions import Fraction as F
from math import factorial,isqrt
from collections import Counter
from itertools import product
import json,sys
def atan(q,k):
 s=sum((-1)**j*q**(2*j+1)/(2*j+1)for j in range(k))
 t=s+(-1)**k*q**(2*k+1)/(2*k+1);return min(s,t),max(s,t)
a,b=atan(F(1,5),32);c,d=atan(F(1,239),20);pl=16*a-4*d;ph=16*b-4*c
def ceil(x,n):return -(-x.numerator*n//x.denominator)
GRID=10**12
def omega(i,L):
 m=min(i%L,(-i)%L)
 if m==0:return F(0)
 if 2*m==L:return F(2)
 z=2*ph*m/L;assert z<pl
 t=sum(F((-1)**(j+1),factorial(2*j))*z**(2*j)for j in range(1,10))
 assert t>0
 return F(ceil(t,10**15),10**15)
def orbit(q,L):
 x,y=q;out=set()
 for i in range(6):
  out.add((x,y));out.add((y,x));x,y=(x-y)%L,x
 assert (x,y)==q
 return out
def groups(L,Q):
 N=L*L;P=set(product(range(L),repeat=2));T=[omega(i,L)for i in range(L)]
 def disp(q):
  x,y=q;v=N*(T[x]+T[y]+T[(x-y)%L]);assert v>0;return v
 direct=Counter();orb=Counter();qorb=orbit(Q,L)
 for q in P-{Q}:direct[disp(((Q[0]-q[0])%L,(Q[1]-q[1])%L))]+=1
 while P:
  a=min(P);O=orbit(a,L);assert O<=P;P-=O
  if Q in O:assert O==qorb;continue
  W=sum(1/disp(((Q[0]-x)%L,(Q[1]-y)%L))for x,y in O)
  m=len(O);d=F(ceil(F(m)/W,10**12),10**12) # outward effective denominator
  orb[d]+=m
 assert sum(direct.values())==N-1 and sum(orb.values())==N-len(qorb)
 return direct,orb,len(qorb)
def kkt(y,G,r,N):
 mass=F(1,4)-r*y
 assert 0<=mass<=(N-r)*y
 c=0;D=F(0);inv=F(0)
 allinv=sum(F(n,d)for d,n in G)
 for i,(d,n)in enumerate(G):
  c+=n;D+=n*d;inv+=F(n,d);x=c*y-mass
  if x<0:continue
  l=x/D
  assert l*d<=y
  if i==len(G)-1 or l*G[i+1][0]>=y:return l*l*D+y*y*(allinv-inv)
 raise AssertionError
def sqhi(y):return F(isqrt(y.numerator*10**40//y.denominator)+1,10**20)
def solve(L,T,G,r,old):
 N=L*L;factor=min(F(1),2/T,F(2842203,5000000)*F(4,9));G=[(d*factor,n)for d,n in sorted(G.items())]
 def exc(q):
  y=F(q,GRID);return kkt(y,G,r,N)>F(1,2*T)*(y/2+sqhi(y)/(2*N)+F(1,4*N*N))
 lo=GRID//(4*N)+1;hi=min(ceil(old,GRID),GRID//(4*r))
 if hi>lo and exc(hi):
  while hi-lo>1:
   mid=(hi+lo)//2
   if exc(mid):hi=mid
   else:lo=mid
  return min(old,F(hi,GRID))
 return old
rows=[]
for L in [12,18,24,30,42]:
 # Literal 60-degree primitive triangular coordinates and their D6 generators.
 vertices=list(product(range(L),repeat=2));E={tuple(sorted(((x,y),((x+dx)%L,(y+dy)%L))))for x,y in vertices for dx,dy in [(1,0),(0,1),(1,-1)]}
 assert len(E)==3*L*L
 R=lambda p:((-p[1])%L,(p[0]+p[1])%L)
 S=lambda p:(p[1],p[0])
 assert all({tuple(sorted((g(a),g(b))))for a,b in E}==E for g in [R,S])
 for q in vertices:
  qR=((q[0]-q[1])%L,q[0])
  assert all(sum(a*b for a,b in zip(q,p))%L==sum(a*b for a,b in zip(qR,R(p)))%L for p in [(1,0),(0,1)])
 for name,Q in [('K',(L//3,2*L//3)),('M',(L//2,0))]:
  D,O,r=groups(L,Q);assert r==(2 if name=='K'else 3)
  for T in map(F,['.5','1','2','4','8','16','32']):
   N=L*L;univ=min(F(1,4*r),F(1,24)+F(1,4*N)if name=='K'else F(1,12)+F(1,3*N))
   # simple physical pair cap for complex Q: sign-free bound from |all pair| at high T
   pair=(F(3,4*N)+(1-F(1,N))*min(F(3,4),F(3,2*T)))/3
   base=min(univ,pair)
   a=solve(L,T,D,1,base);b=solve(L,T,O,r,base)
   b=min(a,b)
   rows.append(dict(L=L,Q=name,T=str(T),simple=str(base*3),direct=str(a*3),orbit=str(b*3),strict=b<base,orb_gain=b<a))
 print('L',L,[(x['Q'],x['T'],float(F(x['simple'])),float(F(x['direct'])),float(F(x['orbit'])))for x in rows if x['L']==L and x['strict']],flush=True)
print('SUMMARY',sum(x['strict']for x in rows),sum(x['orb_gain']for x in rows),len(rows))
print('ROWS',json.dumps(rows,separators=(',',':')))
