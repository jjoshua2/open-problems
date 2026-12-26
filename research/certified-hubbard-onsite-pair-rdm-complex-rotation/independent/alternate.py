import sys,json
from fractions import Fraction as F
from itertools import product
from collections import Counter
from mpmath import iv
from math import isqrt
iv.dps=70
green=json.loads(sys.argv[1]);orb=json.loads(sys.argv[2]);prior=json.loads(sys.argv[3]);rows=json.loads(sys.argv[4]);ct=json.loads(sys.argv[5])
L=8;V=64;vs=list(product(range(L),repeat=2))
def orbit(a,b):return tuple(sorted((min(a,L-a),min(b,L-b))))
counts=Counter(orbit(*x)for x in vs);G={o:F(0) for o in counts};O=sorted(o for o in counts if o!=(0,0))
def neigh(x):
 a,b=x;return [((a+1)%L,b),((a-1)%L,b),(a,(b+1)%L),(a,(b-1)%L)]
# solve only 14 symmetry orbit equations (not author's full 63).
M=[]
for i,o in enumerate(O):
 c=Counter(orbit(*x)for x in neigh(o))
 M.append([F(4*(o==p)-c[p])for p in O]+[F(-1,64)])
for i in range(len(O)):
 j=next(k for k in range(i,len(O))if M[k][i]);M[i],M[j]=M[j],M[i];p=M[i][i];M[i]=[x/p for x in M[i]]
 for j in range(len(O)):
  if j!=i:
   p=M[j][i];M[j]=[x-p*y for x,y in zip(M[j],M[i])]
G.update({p:M[i][-1]for i,p in enumerate(O)});g={x:G[orbit(*x)] for x in vs}
assert [g[x]for x in vs]==list(map(F,green))
assert all(4*g[x]-sum(g[z]for z in neigh(x))==F(x==(0,0))-F(1,64)for x in vs)
edges={tuple(sorted((x,y)))for x in vs for y in neigh(x)};assert len(edges)==128
def v(x):x=F(x);return iv.mpf(x.numerator)/x.denominator
def up(x,n=12):return F((x*10**n).__ceil__(),10**n)
def hi(x):
 s,m,e,b=x._mpi_[1];return F((-1 if s else 1)*m*2**max(e,0),2**max(-e,0))
def coshm(x):
 if not x:return F(0)
 y=(iv.exp(v(x))+iv.exp(v(-x)))/2-1
 return hi(y)
def cap(T,q,R,phi,st):
 w={e:coshm(q*(phi[e[0]]-phi[e[1]]))for e in edges}
 val=sum(w.values())
 if st:
  sides=[]
  for p in (0,1):
   z=F(0)
   for i in vs:
    if sum(i)%2!=p:continue
    x=sum(w[tuple(sorted((i,j)))]**2 for j in neigh(i))
    # retain strict author's outward star discretization
    z+=F(isqrt((x*10**24).__ceil__())+1,10**12)
   sides.append(z)
  val=min([val]+sides)
 return min(F(1),hi(iv.exp(v(-2*q*R+2*val/T))))
for ts,rr in orb.items():
 T=F(ts)
 assert len(rr)==14 and sum(x['m']for x in rr)==63
 for x in rr:
  a,b=x['xy'];o=(a,b);assert counts[o]==x['m']
  phi={z:g[z]-g[((z[0]-a)%L,(z[1]-b)%L)]for z in vs}
  R=phi[0,0]-phi[o];assert R==F(x['R']) and R==sum((phi[i]-phi[j])**2 for i,j in edges)
  assert all(4*phi[z]-sum(phi[y]for y in neigh(z))==int(z==(0,0))-int(z==o)for z in vs)
  ed=cap(T,F(x['edge_q']),R,phi,False);st=min(ed,cap(T,F(x['q']),R,phi,True))
  assert up(ed)==F(x['edge']) and up(st)==F(x['star']),(ts,o,up(ed),up(st),x)
print('all14 reduced Green orbits, 128 edges, 98 directed cap pairs PASS')
for r,z in zip(rows,prior):
 assert (r['p'],r['u'],r['T'],r['diag'])==(z['p'],z['u'],z['T'],z['selected'])
 dL,dU=map(F,z['selected']);T=F(r['T']);p=r['p'];eta=(65-p)*dU/64
 assert F(r['lower'])==dL/64
 if T:
  for k in ('edge','star'):
   cap0=eta
   if str(T) in orb:cap0=min(cap0,(dU+sum(x['m']*min(dU,F(x[k]))for x in orb[str(T)]))/64)
   assert up(cap0)==F(r[k+'_upper'])
  assert F(r['eta_upper'])==eta
 else:assert r['star_upper'] is None and r['edge_upper'] is None and r['eta_upper'] is None
out=[]
for r in rows:
 for z in rows:
  if (r['p'],r['u'])!=(z['p'],z['u']) or F(r['T'])>=F(z['T']):continue
  a=F(r['lower']);b=F(z['edge_upper']);c=F(z['star_upper'])
  out.append([r['p'],r['u'],r['T'],z['T'],str(a),z['eta_upper'],str(b),str(c),a>b,a>c])
assert out==ct
print('72 rows/396 comparisons PASS edge',sum(x[-2]for x in out),'star',sum(x[-1]for x in out))
print('strict star vs eta',sum(F(r['star_upper'])<F(r['eta_upper'])for r in rows if r['tested']),'vs edge',sum(F(r['star_upper'])<F(r['edge_upper'])for r in rows if r['tested']))
# Independent shell count geometry by analytic metric transitions: test all y and edges L=10,16,22.
for n in [10,16,22]:
 vsn=list(product(range(n),repeat=2))
 def dist(x,y):return max(min(abs(a-b),n-abs(a-b))for a,b in zip(x,y))
 for r in range(3,n//2+1):
  R=r//3
  for s in range(r+1):
   y=(r,s);countsx=Counter();countsy=Counter()
   for x in vsn:
    for e in [(1,0),(0,1)]:
     z=((x[0]+e[0])%n,(x[1]+e[1])%n)
     for centre,other,h in [((0,0),y,countsx),(y,(0,0),countsy)]:
      a,b=sorted((dist(x,centre),dist(z,centre)))
      if a<b and b<=R:
       assert b==a+1 and min(dist(x,other),dist(z,other))>=R
       h[b]+=1
   assert countsx==countsy=={j:8*j-4 for j in range(1,R+1)}
print('alternate L10/16/22 bump shell census and disjoint supports PASS')
