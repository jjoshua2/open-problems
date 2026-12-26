from fractions import Fraction as F
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
from itertools import product,combinations,permutations
from math import isqrt
import json
R=json.load(open('rows.json'));prior=json.load(open('prior_rows.json'))
def ex(x):
 if x==0:return F(1),F(1)
 with localcontext()as c:
  c.prec=100;c.rounding=ROUND_FLOOR
  l=Decimal(x.numerator)/Decimal(x.denominator)
  c.rounding=ROUND_CEILING;h=Decimal(x.numerator)/Decimal(x.denominator)
  return F(l.exp().next_minus()),F(h.exp().next_plus())
def sq(x):
 g=10**30;a=isqrt(x.numerator*g*g//x.denominator);return F(a,g),F(a+1,g)
def floor(x,g=10**12):return F(x.numerator*g//x.denominator,g)
def ceil(x,g=10**12):return -floor(-x,g)
classes=[(0,1),(0,2),(1,2),(0,0),(1,1),(2,2)];nvals=[F(a+b,2)for a,b in classes];dvals=[F((a==2)+(b==2),2)for a,b in classes]
# note bool + bool exact count in Python, check
assert dvals[-1]==1
obj={'C':[a*b for a,b in classes],'mismatch':[int(a!=b)for a,b in classes],'gradient2':[(a-b)**2 for a,b in classes],'DH':[int((a,b)==(0,2))for a,b in classes],'DD':[int(a==b==2)for a,b in classes],'SS':[int(a==b==1)for a,b in classes]}
def calc(n,U,T,band):
 f=n/2;k={F('1'):F('1.62113894'),F('.3'):F('.93884351'),F('.6'):F('1.437416399'),F('.875'):F('1.607771556')}[n]/2 if band else 4*f
 lo=f/(1-f)*ex(-k/(f*T))[0];hi=f/(1-f)*ex((k+U*f)/((1-f)*T))[1]
 H=2*sq(F(3))[1];cosh=(ex(H/T)[1]+ex(-H/T)[1])/2;factor=1/(cosh*cosh)
 r0,r1=sq(U*U+16)
 Z={}
 for a,b in product(range(3),repeat=2):
  if a==b==1:E=[F(0),U,(U-r1)/2,(U+r0)/2]
  elif a+b==1:E=[F(-1),F(1)]
  elif a+b==3:E=[U-1,U+1]
  elif a==b==2:E=[2*U]
  else:E=[F(0)]
  Z[a,b]=sum(ex(-e/T)[1]for e in E)
 def routes(a,b):
  r={(a,b,F(0)),(b,a,F(0))}
  if n==1:r|={(2-a,2-b,U*(2-a-b)),(2-b,2-a,U*(2-a-b))}
  return r
 den={}
 for a,b in product(range(3),repeat=2):
  z=F(0)
  for c,d in product(range(3),repeat=2):
   weights=[]
   for p,q,sa in routes(a,b):
    for r,s,sc in routes(c,d):
     weight=ex((sa-sc)/T)[1]
     for x in [r-p,s-q]:weight*=hi**x if x>=0 else lo**x
     weights.append(weight)
   z+=Z[c,d]*min(weights)
  den[a,b]=z
 # independent species-major bit order [u0,u1,d0,d1]
 P=[F(0)]*6
 for bits in product(range(2),repeat=4):
  u=sum(bits[:2]);d=sum(bits[2:]);n0=bits[0]+bits[2];n1=bits[1]+bits[3];doub=bits[0]*bits[2]+bits[1]*bits[3]
  P[classes.index(tuple(sorted([n0,n1])))]+=factor*ex(-U*doub/T)[0]/den[u,d]
 sing=factor/den[1,1];trip=sing+factor/den[0,2]+factor/den[2,0]
 assert P[4]==sing+trip
 return list(map(floor,P)),floor(sing),floor(trip)
# Independent support enumeration via direct 2/3 determinant solutions (no RREF).
def det(M):
 n=len(M);s=F(0)
 for p in permutations(range(n)):
  sign=(-1)**sum(p[i]>p[j]for i in range(n)for j in range(i+1,n));q=F(sign)
  for i in range(n):q*=M[i][p[i]]
  s+=q
 return s
def verts(p,n,l,h):
 N=1-sum(p);B=n-sum(x*y for x,y in zip(p,nvals));D=sum(x*y for x,y in zip(p,dvals));out=[]
 def check(ix,x):
  if any(v<0 for v in x):return
  if sum(x)!=N or sum(v*nvals[i]for i,v in zip(ix,x))!=B:return
  if not l<=D+sum(v*dvals[i]for i,v in zip(ix,x))<=h:return
  r=p[:]
  for i,v in zip(ix,x):r[i]+=v
  out.append(r)
 for i in range(6):check([i],[N])
 for i,j in combinations(range(6),2):
  if nvals[i]!=nvals[j]:
   a=(B-N*nvals[j])/(nvals[i]-nvals[j]);check([i,j],[a,N-a])
  elif dvals[i]!=dvals[j]:
   for d in (l,h):
    a=(d-D-N*dvals[j])/(dvals[i]-dvals[j]);check([i,j],[a,N-a])
 for ix in combinations(range(6),3):
  M=[[F(1)]*3,[nvals[i]for i in ix],[dvals[i]for i in ix]];den=det(M)
  if den==0:continue
  for d in (l,h):
   b=[N,B,d-D];x=[]
   for j in range(3):
    Q=[r[:]for r in M]
    for i in range(3):Q[i][j]=b[i]
    x.append(det(Q)/den)
   check(ix,x)
 assert out;return out
def span(V,w):
 a=[sum(x*y for x,y in zip(r,w))for r in V];return floor(min(a)),ceil(max(a))
counts=dict((k,[0,0,0,0])for k in list(obj)+['singlet','triplet'])
for i,row in enumerate(R):
 n,U,T=map(F,[row['n'],row['U'],row['T']]);p0=prior[i];assert (p0['n'],p0['U'],p0['T'])==(row['n'],row['U'],row['T'])and row['D']==p0['selected']
 l,h=map(F,row['D']);p=list(map(F,row['p']));pc=list(map(F,row['coarse']));pb,s,t=calc(n,U,T,True);qb,_,_=calc(n,U,T,False)
 assert all(a>=b for a,b in zip(pb,p))and all(a>=b for a,b in zip(qb,pc))
 B=verts([F(0)]*6,n,l,h);V=verts(p,n,l,h)
 vals={k:[span(B,w),span(V,w)]for k,w in obj.items()}
 ssmax=vals['SS'][1][1];base_ss=vals['SS'][0][1]
 author_s=F(row['bounds']['singlet'][1][0]);author_t=F(row['bounds']['triplet'][1][0]);assert s>=author_s and t>=author_t
 vals['singlet']=[[F(0),base_ss],[author_s,ssmax-author_t]];vals['triplet']=[[F(0),base_ss],[author_t,ssmax-author_s]]
 assert author_s+author_t<=ssmax
 for k,(a,b)in vals.items():
  assert [list(map(str,q))for q in [a,b]]==row['bounds'][k],(k,row)
  counts[k][0]+=b[0]>a[0];counts[k][1]+=b[1]<a[1];counts[k][2]+=b[0]-a[0]>=F(1,1000);counts[k][3]+=a[1]-b[1]>=F(1,1000)
 print(i,n,U,T,'alternate directed local floors + exact determinant LP all16 endpoints PASS')
assert sum(x[0]+x[1]for x in counts.values())==442 and sum(x[2]+x[3]for x in counts.values())==273
print('counts',counts,'448 endpoints all exact,442 strict273 material6 nonwins')
# Independent species-major dimer direct bit hopping signs: same-spin adjacent modes, signs positive.
def char_at(M,x):
 return det([[F(x*(i==j))-v for j,v in enumerate(r)]for i,r in enumerate(M)])
for U in [2,4,6,8,12]:
 for u,d in product(range(3),repeat=2):
  m=[s for s in range(16)if (s&3).bit_count()==u and ((s>>2)&3).bit_count()==d];idx={s:i for i,s in enumerate(m)}
  H=[[F(0)for t in m]for s in m]
  for i,s in enumerate(m):
   H[i][i]=U*(((s&5)==5)+((s&10)==10))
   for ms in [3,12]:
    if (s&ms).bit_count()==1:H[idx[s^ms]][i]-=1
  def poly(x):
   if u==d==1:return x*(x-U)*(x*x-U*x-4)
   if u+d==1:return x*x-1
   if u+d==3:return (x-U)**2-1
   return x-2*U if u==d==2 else x
  for x in range(len(m)+1):assert char_at(H,x)==poly(x)
print('all45 alternate charpoly interpolation PASS')
# Site geometry and total parity negative control.
for L in [4,6,12]:
 def N(a):return {((a[0]+x)%L,(a[1]+y)%L)for x,y in [(1,0),(-1,0),(0,1),(0,-1)]}
 r0,r1=(0,0),(1,0);b0=N(r0)-{r1};b1=N(r1)-{r0};assert len(b0)==len(b1)==3 and not b0&b1
# Two star jumps in opposite directions preserve total bath count but change individual positions, nonzero amplitude.
def hop(s,i,j):
 if not(s>>j&1)or(s>>i&1):return None
 sign=(-1)**(s&((1<<j)-1)).bit_count();s^=1<<j;sign*=(-1)**(s&((1<<i)-1)).bit_count();return s^(1<<i),sign
x=hop(0b0110,0,2);assert x
y=hop(x[0],3,1);assert y and y[0]==0b1001 and (y[0]&12).bit_count()==(0b0110&12).bit_count() and y[1]*x[1] in (-1,1)
print('literal disjoint stars and total-parity survives interstar cross exact PASS')
# Species-major spin ladder independently identifies m=0 singlet/triplet. Both singly occupied mask9/6, each has zero H expectation and cross entry.
# S+ acts from down0->up0 or down1->up1. Equal coefficients physical singlet in species-major ordering.
uplus={}
for s in [6,9]:
 a=[]
 for i,j in [(0,2),(1,3)]:
  v=hop(s,i,j)
  if v:a.append(v)
 assert len(a)==1 and a[0][0]==3;uplus[s]=a[0][1]
assert uplus[6]==-uplus[9]
# On these masks each hop creates doublon/hole (not either singly occupied mask), interaction diagonals zero.
for s in [6,9]:
 assert not((s&5)==5 or (s&10)==10)
 assert all((s^m) not in [6,9]for m in [3,12] if (s&m).bit_count()==1)
print('independent species-major singlet/triplet m0 pure expectations and spin ladder PASS')
