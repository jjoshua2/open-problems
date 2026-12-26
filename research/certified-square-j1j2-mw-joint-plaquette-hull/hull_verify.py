from fractions import Fraction as F
from math import factorial,isqrt
from collections import Counter
from itertools import product
import json,sys
old=json.load(open(sys.argv[1]));ledger=json.load(open(sys.argv[2]))
LBS={x.split(',')[0]:-F(x.split(',')[1])for x in ledger}
def atan(q,k):
 s=sum((-1)**j*q**(2*j+1)/(2*j+1)for j in range(k));t=s+(-1)**k*q**(2*k+1)/(2*k+1)
 return min(s,t),max(s,t)
a,b=atan(F(1,5),32);c,d=atan(F(1,239),20);pl=16*a-4*d;ph=16*b-4*c
def ceil(x,n):return -(-x.numerator*n//x.denominator)
def dn(x,n):return F(x.numerator*n//x.denominator,n)
GRID=10**12
def omega(i,L):
 m=min(i%L,(-i)%L)
 if m==0:return F(0),F(0)
 if 2*m==L:return F(2),F(2)
 lo=2*pl*m/L;hi=2*ph*m/L;assert hi<pl
 def f(z,n):return sum(F((-1)**(j+1),factorial(2*j))*z**(2*j)for j in range(1,n+1))
 return dn(f(lo,10),10**15),F(ceil(f(hi,9),10**15),10**15)
def orb(q,L):
 x,y=q;return {(u%L,v%L)for a,b in [(x,y),(y,x)]for u,v in product((a,-a),(b,-b))}
def prep(L,J,T,ell,Q):
 N=L*L;s=list(product(range(L),repeat=2));a=min(F(3,4),(1+J)/T);b=J*a;e=ell/2
 # Exact local plaquette joint spectral hull of S_A,S_B,S_tot; vertices c1,c2=(0,-3/4),(-1/2,1/4),(1/4,1/4).
 # Variables x=-c1,z=-J*c2. Intersect hull and box with x+z<=ell/2.
 inequalities=[(F(1),F(0),a),(-F(1),F(0),a),(F(0),F(1),b),(F(0),-F(1),b),(F(1),F(1),e),
 (F(2),1/J,F(3,4)),(-F(4),1/J,F(3,4)),(F(0),-1/J,F(1,4))]
 from itertools import combinations
 vertices=set()
 for (a0,b0,c0),(a1,b1,c1) in combinations(inequalities,2):
  det=a0*b1-a1*b0
  if not det:continue
  x=(c0*b1-c1*b0)/det;z=(a0*c1-a1*c0)/det
  if all(u*x+v*z<=w for u,v,w in inequalities):vertices.add((x,z))
 assert vertices
 O=[omega(i,L)for i in range(L)];D={}
 for x,y in s:
  if not(x or y):continue
  n=[O[x][i]+O[y][i]for i in [0,1]]
  m=[O[(x+y)%L][i]+O[(x-y)%L][i]for i in [0,1]]
  v=max(u*n[u>=0]+w*m[w>=0]for u,w in vertices)
  d=N*F(4,3)*v
  oldd=N*F(4,3)*a*(n[1]+J*m[1])
  assert 0<d<=oldd
  D[x,y]=d
 def k(q):return ((Q[0]-q[0])%L,(Q[1]-q[1])%L)
 direct=Counter(D[k(q)]for q in s if q!=Q)
 R=set(s);group=Counter();r=0
 while R:
  q=min(R);O=orb(q,L);assert O<=R;R-=O
  if Q in O:r=len(O);continue
  m=len(O);v=sum(1/D[k(q)]for q in O);d=F(ceil(F(m)/v,10**12),10**12);group[d]+=m
 assert sum(direct.values())==N-1 and sum(group.values())==N-r
 return direct,group,r
def kkt(y,G,r,N):
 mass=F(1,4)-r*y;assert 0<=mass<=(N-r)*y
 c=0;D=F(0);inv=F(0);allinv=sum(F(n,d)for d,n in G)
 for i,(d,n)in enumerate(G):
  c+=n;D+=n*d;inv+=F(n,d);x=c*y-mass
  if x<0:continue
  l=x/D;assert l*d<=y
  if i==len(G)-1 or l*G[i+1][0]>=y:return l*l*D+y*y*(allinv-inv)
 raise AssertionError
def sqhi(y):return F(isqrt(y.numerator*10**40//y.denominator)+1,10**20)
def solve(N,T,G,r,old):
 G=sorted(G.items())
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
out=[]
for a in old:
 L=a['L'];J=F(a['J']);T=F(a['T']);N=L*L
 id=f'J1J2/square_{N}_P_'+str(float(J))
 if id in LBS:ell=LBS[id]
 else:
  assert L in (4,6)and J==F(1,2);ell=F(3,4)
 for name,Q in [('Neel',(L//2,L//2)),('stripe',(L//2,0))]:
  D,O,r=prep(L,J,T,ell,Q);assert r==1 if name=='Neel'else r==2
  oldy=F(a['new'])/3
  direct=solve(N,T,D,1,oldy)
  orbval=solve(N,T,O,r,min(oldy,F(1,4*r)))
  v=min(direct,orbval)
  assert v<=oldy
  out.append(dict(L=L,J=str(J),T=str(T),Q=name,old=a['new'],direct=str(3*direct),new=str(3*v),strict=v<oldy,material=3*(oldy-v)>=F(1,1000),rescued=not a['strict'] and v<oldy))
 if a['T']=='32':print('case',L,a['J'],sum(z['strict']for z in out if z['L']==L and z['J']==a['J']),flush=True)
print('SUMMARY',*[sum(z[k]for z in out)for k in ['strict','material','rescued']],len(out))
print('ROWS',json.dumps(out,separators=(',',':')))
