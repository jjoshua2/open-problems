ROWS="[[\".01\",\".61\",\".61\",\"177319888447/1000000000000\",\"35803347081/200000000000\",\"-189232867951/500000000000\",\"-188985315387/500000000000\",\"-377970630773/1000000000000\"],[\".05\",\".61\",\".58\",\"125781799003/1000000000000\",\"27331334207/200000000000\",\"-4904147801/12500000000\",\"-389858037679/1000000000000\",\"-194929018839/500000000000\"],[\".1\",\".67\",\".64\",\"63155632709/1000000000000\",\"79605083457/1000000000000\",\"-204999219977/500000000000\",\"-101257287389/250000000000\",\"-81005829911/200000000000\"],[\".12\",\".70\",\".67\",\"39719057957/1000000000000\",\"57273932691/1000000000000\",\"-41738094687/100000000000\",\"-411343299953/1000000000000\",\"-25708956247/62500000000\"],[\".13\",\".73\",\".70\",\"3570669647/125000000000\",\"46401571287/1000000000000\",\"-421159290769/1000000000000\",\"-25910219833/62500000000\",\"-414563517327/1000000000000\"],[\".14\",\".77\",\".73\",\"17930564561/1000000000000\",\"17973223579/500000000000\",\"-424996358243/1000000000000\",\"-208913148769/500000000000\",\"-417826297537/1000000000000\"],[\".15\",\".84\",\".77\",\"4022536813/500000000000\",\"25970375329/1000000000000\",\"-428891086781/1000000000000\",\"-421131400891/1000000000000\",\"-42113140089/100000000000\"],[\".155\",\".92\",\".80\",\"706384099/200000000000\",\"4239882847/200000000000\",\"-86171902319/200000000000\",\"-422799672623/1000000000000\",\"-211399836311/500000000000\"],[\".16\",null,\".84\",\"0\",\"4152207259/250000000000\",\"-108210400501/250000000000\",\"-106119580341/250000000000\",\"-424478321363/1000000000000\"],[\".165\",null,\".88\",\"0\",\"6134858207/500000000000\",\"-434837044011/1000000000000\",\"-213083630487/500000000000\",\"-426167260973/1000000000000\"],[\".17\",null,\".92\",\"0\",\"4098745041/500000000000\",\"-436845505191/1000000000000\",\"-85573280191/200000000000\",\"-213933200477/500000000000\"],[\".175\",null,\"1.06\",\"0\",\"223811863/50000000000\",\"-438866640239/1000000000000\",\"-214787824129/500000000000\",\"-429575648257/1000000000000\"],[\".18\",null,\"1.33\",\"0\",\"1357828183/1000000000000\",\"-88180019141/200000000000\",\"-215647454379/500000000000\",\"-431294908757/1000000000000\"],[\".185\",null,null,\"0\",\"0\",\"-442945514011/1000000000000\",\"-433024088441/1000000000000\",\"-10825602211/25000000000\"],[\".19\",null,null,\"0\",\"0\",\"-222501268413/500000000000\",\"-108690773587/250000000000\",\"-434763094347/1000000000000\"],[\".2\",null,null,\"0\",\"0\",\"-449149975257/1000000000000\",\"-17530808903/40000000000\",\"-219135111287/500000000000\"]]"

from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter,defaultdict
from functools import lru_cache
import json,sympy as sy
# Independent actual graph: dimer pairing via parity, determine occupied plaquette by literal physical dimer.
for L in [4,6,8,10,12,14]:
 sites=list(product(range(L),repeat=2))
 dims={frozenset((s,((s[0]+(-1)**s[1])%L,(s[1]+(-1)**s[0])%L))) for s in sites}
 assert len(dims)==L*L//2 and all(len(d)==2 for d in dims)
 inc=defaultdict(list);tiles={}
 sides={frozenset((s,((s[0]+dx)%L,(s[1]+dy)%L))) for s in sites for dx,dy in [(1,0),(0,1)]}
 for s in sites:
  x,y=s;t=frozenset(((x+i)%L,(y+j)%L)for i,j in product([0,1],repeat=2))
  p=[d for d in dims if d<=t]
  if not p:continue
  assert len(p)==1
  d=p[0];o=t-d;local={frozenset((i,j)) for i in d for j in o}|{d}
  assert all(e in sides or e in dims for e in local)
  tiles[s]=(t,d,local)
  for v in t:inc[v].append(s)
 assert len(tiles)==L*L//2 and all(len(inc[s])==2 for s in sites)
 E=Counter(e for t,d,es in tiles.values() for e in es)
 assert set(E)==dims|sides and set(E.values())=={1}
 C=Counter();B=Counter();Q=Counter()
 for s,(a,b) in inc.items():
  t,d,es=tiles[a];u,e,fs=tiles[b];assert t&u=={s} and ((s in d)!=(s in e))
  C.update(t|u);B.update(es|fs);Q.update([a,b])
 assert len(C)==L*L and set(C.values())=={7} and set(B)==set(E) and set(B.values())=={4} and set(Q.values())=={4}
print('independent six torus literal-dimer reverse-incidence cover site7/bond4/patch4 PASS',flush=True)
# Independent physical Pauli H and literal rank-one diagonal-triplet singlet vector:
# v=2|++-->+2|--++>-Σ four |one-up each diagonal>, norm12.
def block(m):
 states=[s for s in range(128) if s.bit_count()==m];idx={s:i for i,s in enumerate(states)};n=len(states);I=sy.eye(n)
 def bond(i,j):
  S=sy.zeros(n)
  for s,k in idx.items():
   a=(s>>i)&1;b=(s>>j)&1;S[k,k]=1 if a==b else -1
   if a!=b:S[idx[s^(1<<i)^(1<<j)],k]=2
  return S
 def patch(d,o):
  H=bond(*d)/4+sy.Rational(1,5)*sum((bond(i,j) for i in d for j in o),sy.zeros(n))
  loc=sum(1<<j for j in d+o);cs=defaultdict(list)
  for s,k in idx.items():
   a=sum((s>>i)&1 for i in d);b=sum((s>>i)&1 for i in o)
   if a+b==2:
    c=sy.Integer(2 if a in (0,2) else -1);cs[s&~loc].append((k,c))
  P=sy.zeros(n)
  for entries in cs.values():
   assert sum(c*c for k,c in entries)==12
   for i,c in entries:
    for j,d0 in entries:P[i,j]+=c*d0/12
  assert P.T==P and P*P==P and H*P==sy.Rational(-27,20)*P
  return H,P
 h,p=patch((0,1),(2,3));j,q=patch((4,5),(0,6))
 H=h+j;A=p+q
 K0=p.col_join(q).nullspace();K=sy.Matrix.hstack(*K0) if K0 else sy.zeros(n,0)
 assert A*K==sy.zeros(n,K.cols) and K.cols+A.rank()==n
 Q=K*(K.T*K).inv()*K.T if K.cols else sy.zeros(n)
 assert Q==Q.T and Q*Q==Q and A*Q==sy.zeros(n)
 return H,A,Q,p,q
B=[block(m) for m in range(4)]
assert sum(2*p.trace() for H,A,Q,p,q in B)==8 and sum(2*q.trace() for H,A,Q,p,q in B)==8
assert sum(2*Q.rank() for H,A,Q,p,q in B)==112
assert sum(2*H.rows for H,A,Q,p,q in B)==128
print('literal diagonal triplet-singlet vector rank1 local/8 extended, stacked kernel and orthogonal compression rank112 PASS',flush=True)
x=sy.Symbol('x')
# Exact independent charpoly with direct orthogonal projector for compression, factor isolation and exact count_roots.
def all_roots(poly):
 allr=[]
 for f,m in poly.sqf_list()[1]:
  it=f.intervals(eps=sy.Rational(1,10**24))
  assert sum(n for pair,n in it)==f.degree()
  for (a,b),n in it:
   assert n==1 and a<=b
   if a==b:assert f.eval(a)==0
   else:assert f.eval(a)!=0 and f.eval(b)!=0 and f.count_roots(a,b)==1
   allr.append((a,b,m))
 allr.sort()
 assert sum(m for a,b,m in allr)==poly.degree()
 assert all(b<c for (a,b,m),(c,d,n) in zip(allr,allr[1:]))
 return [(F(str(a)),F(str(b)),2*int(m)) for a,b,m in allr]
@lru_cache(None)
def spec(a):
 out=[]
 for H,A,Q,p,q in B:
  if a is None:
   poly=sy.Poly((Q*H*Q).charpoly(x).as_expr(),x).exquo(sy.Poly(x**A.rank(),x))
  else:poly=sy.Poly((H+sy.Rational(a.numerator,a.denominator)*A).charpoly(x).as_expr(),x)
  if poly.degree():out+=all_roots(poly)
 assert sum(d for lo,hi,d in out)==(112 if a is None else 128)
 return out
# independent single spectrum exact angular multiplets, target rank1, other triplet sectors etc.
def single(a):
 L=[(-F(27,20),1),(-F(3,4),4),(-F(11,20),3),(F(1,4),3),(F(21,20),5)]
 return [(L[i][0]+(a if i==0 else 0),)*2+(L[i][1],) for i in range(5) if a is not None or i!=0]
D=1<<180
def fl(x):return F(x*D//1,D)
def ce(x):return -fl(-x)
@lru_cache(None)
def eneg(x):
 assert x>=0
 k=0
 while x>F(1,8):x/=2;k+=1
 s=t=F(1)
 for j in range(1,65):t*=x/j;s+=t
 a,b=fl(s),ce(s+t*x/65/(1-x/66))
 for _ in range(k):a,b=fl(a*a),ce(b*b)
 return fl(1/b),ce(1/a)
@lru_cache(None)
def logb(x):
 assert x>=1
 k=0
 while x>2:x/=2;k+=1
 def calc(y):
  z=(y-1)/(y+1);v=sum(2*z**(2*j+1)/(2*j+1) for j in range(80))
  return v,v+2*z**161/(161*(1-z*z))
 a,b=calc(x);c,d=calc(F(2));return a+k*c,b+k*d
def dn(x):return F(x*10**12//1,10**12)
def up(x):return -dn(-x)
def fbound(T,L,C,d):
 m=min(a for a,b,n in L)
 zl=sum(n*eneg(d*(b-m)/(C*T))[0]for a,b,n in L)
 zh=sum(n*eneg(d*(a-m)/(C*T))[1]for a,b,n in L)
 return m/C-T/d*logb(zh)[1],m/C-T/d*logb(zl)[0]
U=F('-.432631487')
assert (-F(3,8)-U)/F(3,10)==F(57631487,300000000)
wins=res=sf=pf=0
for ts,a1,a2,v1,v2,u1,l2,u2 in json.loads(ROWS):
 T=F(ts);si=fbound(T,single(None),2,4);pi=fbound(T,spec(None),4,7)
 assert up(si[1])==F(u1) and dn(pi[0])==F(l2) and up(pi[1])==F(u2)
 if a1 is None:assert si[1]<U and F(v1)==0;sf+=1
 else:
  a=F(a1);assert dn(max(F(0),2*(fbound(T,single(a),2,4)[0]-U)/a))==F(v1)>0
 if a2 is None:assert pi[1]<U and F(v2)==0;pf+=1
 else:
  a=F(a2);assert dn(max(F(0),2*(fbound(T,spec(a),4,7)[0]-U)/a))==F(v2)>0
 wins+=F(v2)>F(v1);res+=F(v1)==0<F(v2)
 print('exact',ts,flush=True)
assert (wins,res,sf,pf)==(13,5,8,3)
print('all16 alternate finite/ceiling exact, 13 gains/5 rescues/8 single +3 pair whole-family nonwins PASS',flush=True)
