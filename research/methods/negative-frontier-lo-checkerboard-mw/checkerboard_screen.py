from fractions import Fraction as F
from math import factorial,isqrt
from itertools import product,combinations
from collections import Counter
import json
def atan(q,k):
 s=sum((-1)**j*q**(2*j+1)/(2*j+1)for j in range(k));t=s+(-1)**k*q**(2*k+1)/(2*k+1)
 return min(s,t),max(s,t)
a,b=atan(F(1,5),32);c,d=atan(F(1,239),20);pl=16*a-4*d;ph=16*b-4*c
GRID=10**12
def ceil(x,n):return -(-x.numerator*n//x.denominator)
def dn(x,n):return F(x.numerator*n//x.denominator,n)
def omega(i,L):
 m=min(i%L,(-i)%L)
 if m==0:return F(0),F(0)
 if 2*m==L:return F(2),F(2)
 lo=2*pl*m/L;hi=2*ph*m/L;assert hi<pl
 def f(z,n):return sum(F((-1)**(j+1),factorial(2*j))*z**(2*j)for j in range(1,n+1))
 return dn(f(lo,10),10**15),F(ceil(f(hi,9),10**15),10**15)
# Square parent vertex r joins four spin sites, horizontal/vertical anchored edges.
arms=[(0,0,0),(-1,0,0),(0,0,1),(0,-1,1)]
side=[(i,j)for i in (0,1)for j in (2,3)]
diag=[(0,1),(2,3)]
def ch(q,p,L):
 x,y,l=q;a,b,c=p
 return (2*x*a+2*y*b+L*l*c)%(2*L)
def geometry(L):
 S=list(product(range(L),range(L),range(2)));N=len(S)
 def allE(pairs):
  return {tuple(sorted((((r+arms[i][0])%L,(s+arms[i][1])%L,arms[i][2]),((r+arms[j][0])%L,(s+arms[j][1])%L,arms[j][2]))))for r,s in product(range(L),repeat=2)for i,j in pairs}
 a,b=allE(side),allE(diag);assert len(a)==2*N and len(b)==N and not(a&b)
 # physical checkerboard mapping to original square spin coordinates x=r+s, y=r-s; offset for H edge midpoint and V edge midpoint.
 # doubled edge center → original checkerboard vertex integer: H at (r+s,r-s), V at (r+s,r-s-1) relative convention.
 def rot(p):
  x,y,c=p
  return ((-y-(c==1))%L,x,1-c)
 def tx(p):x,y,c=p;return ((x+1)%L,y,c)
 def ty(p):x,y,c=p;return (x,(y+1)%L,c)
 for E in [a,b]:
  for g in [rot,tx,ty]:assert {tuple(sorted((g(i),g(j))))for i,j in E}==E
  O={next(iter(E))};todo=list(O)
  for i,j in todo:
   for g in [rot,tx,ty]:
    k=tuple(sorted((g(i),g(j))))
    if k not in O:O.add(k);todo.append(k)
  assert O==E
 return S
def vertices(T,level):
 # c_side,c_diag joint tetra spin1 Casimir triangle; x=-c_side,z=-c_diag.
 # On exact spin1 bond c∈[-2,1], derivative site-deletion bound <=(3/2)*(18/2)*β=13.5β.
 a=min(F(2),F(27,2*T));b=min(F(1),F(27,2*T))
 I=[(F(1),F(0),a),(-F(1),F(0),b),(F(0),F(1),a),(F(0),-F(1),b)]
 if level>=1:I += [(F(2),F(1),F(4089,2500))]
 if level>=2:I += [(-F(3),F(1),F(2)),(F(2),F(1),F(2)),(F(0),-F(1),F(1))]
 V=set()
 for (a,b,c),(d,e,f)in combinations(I,2):
  det=a*e-d*b
  if not det:continue
  x=(c*e-f*b)/det;y=(a*f-d*c)/det
  if all(u*x+v*y<=w for u,v,w in I):V.add((x,y))
 assert V;return V
def prep(L,T,S,level):
 V=vertices(T,level);O=[omega(i,2*L)for i in range(2*L)]
 D={}
 for q in S:
  if q==(0,0,0):continue
  a=[sum(O[(ch(q,arms[i],L)-ch(q,arms[j],L))%(2*L)][k]for i,j in side)for k in [0,1]]
  b=[sum(O[(ch(q,arms[i],L)-ch(q,arms[j],L))%(2*L)][k]for i,j in diag)for k in [0,1]]
  d=F(4*L*L,3)*max(x*a[x>=0]+y*b[y>=0]for x,y in V)
  assert d>0;D[q]=d
 return Counter(D.values())
def kkt(y,G,N):
 mass=F(2,3)-y;assert 0<=mass<=(N-1)*y
 c=0;D=F(0);inv=F(0);allinv=sum(F(n,d)for d,n in G)
 for i,(d,n)in enumerate(G):
  c+=n;D+=n*d;inv+=F(n,d);a=c*y-mass
  if a<0:continue
  l=a/D;assert l*d<=y
  if i==len(G)-1 or l*G[i+1][0]>=y:return l*l*D+y*y*(allinv-inv)
 raise AssertionError
def sqhi(y):return F(isqrt(y.numerator*10**40//y.denominator)+1,10**20)
def solve(N,T,G,base):
 G=sorted(G.items())
 def exc(q):
  y=F(q,GRID);return kkt(y,G,N)>F(1,2*T)*(2*y+2*sqhi(F(2,3)*y)/N+F(2,3*N*N))
 lo=2*GRID//(3*N)+1;hi=min(ceil(base,GRID),2*GRID//3)
 if hi>lo and exc(hi):
  while hi-lo>1:
   mid=(hi+lo)//2
   if exc(mid):hi=mid
   else:lo=mid
  return min(base,F(hi,GRID))
 return base
rows=[]
for L in [8,16,24,32]:
 S=geometry(L);N=len(S)
 for T in map(F,['.5','1','2','4','8','16','32']):
  base=min((1+F(1,N))/3,(F(2,N)+(1-F(1,N))*min(F(2),F(27,2*T)))/3)
  D=[prep(L,T,S,k)for k in [0,1,2]]
  v=[solve(N,T,g,base)for g in D]
  assert v[2]<=v[1]<=v[0]<=base
  rows.append(dict(L=L,N=N,T=str(T),baseline=str(3*base),box=str(3*v[0]),energy=str(3*v[1]),hull=str(3*v[2]),strict=v[2]<base,energy_gain=v[1]<v[0],hull_gain=v[2]<v[1]))
 print('L',L,[(x['T'],float(F(x['baseline'])),float(F(x['box'])),float(F(x['energy'])),float(F(x['hull'])))for x in rows if x['L']==L],flush=True)
print('SUMMARY',*[sum(z[k]for z in rows)for k in ['strict','energy_gain','hull_gain']],len(rows))
print('ROWS',json.dumps(rows,separators=(',',':')))
