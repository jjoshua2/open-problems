from fractions import Fraction as F
from math import factorial,isqrt
from collections import Counter
from itertools import product,combinations
import json
# direct 4-spin Pauli-scaled A,B matrices; exact joint-projector rank checks.
n=16;I=[[F(i==j)for j in range(n)]for i in range(n)]
def M(edges):
 A=[[F(0)for j in range(n)]for i in range(n)]
 for s in range(n):
  for i,j in edges:
   d=((s>>i)^(s>>j))&1;A[s][s]+=1-2*d
   if d:A[s^(1<<i)^(1<<j)][s]+=2
 return A
def add(A,B,x=F(1)):return [[a+x*b for a,b in zip(r,s)]for r,s in zip(A,B)]
def scale(A,x):return [[x*a for a in r]for r in A]
def mul(A,B):return [[sum(a*b for a,b in zip(r,s))for s in zip(*B)]for r in A]
def tr(A):return sum(A[i][i]for i in range(n))
A=M([(0,1),(0,2),(1,3),(2,3)]);B=M([(0,3),(1,2)]);assert mul(A,B)==mul(B,A)
levelsA=[-8,-4,0,4];levelsB=[-6,-2,2]
def projector(A,v,ls):
 out=I
 for w in ls:
  if w!=v:out=scale(mul(out,add(A,I,-w)),F(1,v-w))
 return out
sumP=[[F(0)for j in range(n)]for i in range(n)];ranks={}
for a,b in product(levelsA,levelsB):
 P=mul(projector(A,a,levelsA),projector(B,b,levelsB));assert mul(P,P)==P
 assert mul(A,P)==scale(P,a)and mul(B,P)==scale(P,b)
 if tr(P):
  assert tr(P).denominator==1 and tr(P)>0;ranks[a,b]=int(tr(P))
 sumP=add(sumP,P)
assert sumP==I and ranks=={(0,-6):1,(0,-2):6,(-8,2):1,(-4,2):3,(4,2):5}
assert min(F(a+b,4)for a,b in ranks)==F(-3,2)
print('literal 16x16 joint spectral projectors PASS',ranks)
def atan(x,n):
 s=sum((-1)**j*x**(2*j+1)/F(2*j+1)for j in range(n));t=s+(-1)**n*x**(2*n+1)/F(2*n+1);return min(s,t),max(s,t)
al,ah=atan(F(1,2),70);bl,bh=atan(F(1,3),50);pl,pu=4*(al+bl),4*(ah+bh)
def ceil(x,n):return F(-((-x.numerator*n)//x.denominator),n)
def floor(x,n):return F(x.numerator*n//x.denominator,n)
def omega(j,L):
 k=min(j%L,(-j)%L)
 if k==0:return F(0),F(0)
 if 2*k==L:return F(2),F(2)
 lo=2*pl*k/L;hi=2*pu*k/L;assert hi<pl
 def pol(t,n):return sum((-1)**(j+1)*t**(2*j)/factorial(2*j)for j in range(1,n+1))
 return floor(pol(lo,12),10**18),ceil(pol(hi,13),10**18)
# sequential rational halfplane clipping of existing rectangle (not pairwise boundary enumeration)
def clip(P,u,v,w):
 Q=[]
 for a,b in zip(P,P[1:]+P[:1]):
  fa=u*a[0]+v*a[1]-w;fb=u*b[0]+v*b[1]-w
  if fa<=0:Q.append(a)
  if (fa<0<fb)or(fb<0<fa):
   t=fa/(fa-fb);Q.append((a[0]+t*(b[0]-a[0]),a[1]+t*(b[1]-a[1])))
 return list(dict.fromkeys(Q))
def group_geometry(L):
 S=list(product(range(L),repeat=2));N=len(S)
 E=[set()for _ in range(2)]
 for x,y in S:
  for j,offs in [(0,[(1,0),(0,1)]),(1,[(1,1),(1,-1)])]:
   for a,b in offs:E[j].add(tuple(sorted(((x,y),((x+a)%L,(y+b)%L)))))
 assert len(E[0])==len(E[1])==2*N
 # literal periodic plaquettes; four NN edges each twice and 2 diagonals each once
 c1=Counter();c2=Counter()
 for x,y in S:
  p=[(x,y),((x+1)%L,y),(x,(y+1)%L),((x+1)%L,(y+1)%L)]
  for i,j in [(0,1),(0,2),(1,3),(2,3)]:c1[tuple(sorted((p[i],p[j])))]+=1
  for i,j in [(0,3),(1,2)]:c2[tuple(sorted((p[i],p[j])))]+=1
 assert set(c1)==E[0]and set(c1.values())=={2}and set(c2)==E[1]and set(c2.values())=={1}
 maps=[lambda p:((-p[1])%L,p[0]),lambda p:(p[1],p[0]),lambda p:((p[0]+1)%L,p[1]),lambda p:(p[0],(p[1]+1)%L)]
 for es in E:
  for g in maps:assert {tuple(sorted((g(a),g(b))))for a,b in es}==es
  x=next(iter(es));seen={x};Q=[x]
  for a,b in Q:
   for g in maps:
    x=tuple(sorted((g(a),g(b))))
    if x not in seen:seen.add(x);Q.append(x)
  assert seen==es
 # D4 reciprocal from actual maps specified by q rotations/reflections; translations give global phase only.
 rest=set(S);O=[]
 while rest:
  q=min(rest);seen={q};queue=[q]
  for x,y in queue:
   for z in [((-y)%L,x),(y,x)]:
    if z not in seen:seen.add(z);queue.append(z)
  assert seen<=rest;rest-=seen;O.append(seen)
 # literal edge histogram independently shows NN/NNN dispersion per site
 H=[Counter(((a[0]-b[0])%L,(a[1]-b[1])%L)for a,b in es)for es in E]
 tab=[omega(j,L)for j in range(L)]
 D={}
 for k in S:
  d=[]
  for hist in H:d.append(tuple(sum(c*tab[(k[0]*x+k[1]*y)%L][i]for (x,y),c in hist.items())/N for i in [0,1]))
  D[k]=d
 return S,O,D
def groups(L,J,T,ell,Q,pre,hull):
 N=L*L;S,O,D=pre;b=min(F(3,4),(1+J)/T);z=J*b
 P=[(-b,-z),(b,-z),(b,z),(-b,z)]
 P=clip(P,F(1),F(1),ell/2)
 if hull:
  for a,c,d in [(F(2),1/J,F(3,4)),(-F(4),1/J,F(3,4)),(F(0),-1/J,F(1,4))]:P=clip(P,a,c,d)
 assert P
 f={}
 for k,(A,B)in D.items():
  if k==(0,0):continue
  d=max(x*(A[1]if x>=0 else A[0])+z*(B[1]if z>=0 else B[0])for x,z in P)*F(4*N,3);assert d>0;f[k]=d
 def diff(q):return ((Q[0]-q[0])%L,(Q[1]-q[1])%L)
 direct=Counter(f[diff(q)]for q in S if q!=Q);group=Counter();r=0
 for o in O:
  if Q in o:r=len(o);continue
  den=ceil(F(len(o))/sum(1/f[diff(q)]for q in o),10**15);group[den]+=len(o)
 assert sum(group.values())==N-r
 return direct,group,r
def exc(y,N,T,G,r):
 s=F(1,4)-r*y
 if s<0:return True
 assert s<=(N-r)*y
 D=list(G.items());active=D
 while True:
  c=sum(n for d,n in active);A0=sum(d*n for d,n in active)
  if not active:
   assert s==0;lam=max(y/d for d,n in D);break
  lam=(c*y-s)/A0;assert lam>=0
  new=[(d,n)for d,n in active if lam*d<y]
  if len(new)==len(active):break
  if not new:
   assert s==0;lam=max(y/d for d,n in D);break
  active=new
 dual=sum(n*(2*lam*y-lam*lam*d if lam*d<y else y*y/d)for d,n in D)-2*lam*s
 root=F(isqrt(y.numerator*10**48//y.denominator)+1,10**24)
 return dual>F(1,2*T)*(y/2+root/(2*N)+F(1,4*N*N))
E=json.load(open('energy_rows.json'));H=json.load(open('hull_rows.json'));old=json.load(open('prior_rows.json'));prior={(r['L'],r['J'],r['T']):r for r in old};LBS={l.split(',')[0]:-F(l.split(',')[1])for l in json.load(open('energy_ledger.json'))};cache={}
checked=0
for mode,rows in [(False,E),(True,H)]:
 for row in rows:
  L=row['L'];N=L*L;J=F(row['J']);T=F(row['T']);name=row['Q'];Q=(L//2,L//2 if name=='Neel'else 0)
  if L not in cache:cache[L]=group_geometry(L)
  ident=f'J1J2/square_{N}_P_'+str(float(J));ell=LBS.get(ident,F(3,4));assert ident in LBS or (L in (4,6)and J==F(1,2))
  D,O,r=groups(L,J,T,ell,Q,cache[L],mode);assert r==(1 if name=='Neel'else 2)
  base=F(prior[L,row['J'],row['T']]['new']);direct,new=F(row['direct']),F(row['new']);assert base==F(row['old'])and new<=direct<=base
  if direct<base:assert exc(direct/3,N,T,D,1);checked+=1
  if new<direct:
   if new<=F(3,4*r):assert exc(new/3,N,T,O,r)or new==F(3,4*r);checked+=1
   else:raise AssertionError
  assert row['strict']==(new<base)and row['material']==(base-new>=F(1,1000))and row['rescued']==(not prior[L,row['J'],row['T']]['strict']and new<base)
 print('hull'if mode else'energy',len(rows),'all endpoints exact checked and counts',sum(r['strict']for r in rows),sum(r['material']for r in rows),sum(r['rescued']for r in rows),flush=True)
assert len(E)==len(H)==336
assert all(F(h['new'])<=F(e['new']) for e,h in zip(E,H))
assert sum(F(h['new'])<F(e['new'])for e,h in zip(E,H))==14 and sum(F(e['new'])-F(h['new'])>=F(1,1000)for e,h in zip(E,H))==10
assert sum(h['strict'] and F(h['T'])==2 for h in H)==10
print('all336 matched comparisons 133 strict108 material19 rescues,14/10 hull-over-energy,10 T2, independent exact exclusions',checked,'PASS')
