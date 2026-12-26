ROWS="[[\"1/100\",\"common\",\"144043794721/250000000000\",\"14472201943/25000000000\",false],[\"1/100\",\"quintet\",\"14030722907/200000000000\",\"3509266019/50000000000\",true],[\"1/50\",\"common\",\"68568019721/125000000000\",\"553117790939/1000000000000\",false],[\"1/50\",\"quintet\",\"7425747153/100000000000\",\"74480368177/1000000000000\",true],[\"3/100\",\"common\",\"521124171981/1000000000000\",\"26322543247/50000000000\",false],[\"3/100\",\"quintet\",\"78446137419/1000000000000\",\"19731213961/250000000000\",true],[\"1/25\",\"common\",\"61796702273/125000000000\",\"498839675351/1000000000000\",false],[\"1/25\",\"quintet\",\"82650503707/1000000000000\",\"3341068831/40000000000\",true],[\"1/20\",\"common\",\"93531827773/200000000000\",\"235116582147/500000000000\",false],[\"1/20\",\"quintet\",\"86903171999/1000000000000\",\"44147236309/500000000000\",true],[\"3/50\",\"common\",\"17664888187/40000000000\",\"220288262641/500000000000\",true],[\"3/50\",\"quintet\",\"5700005429/62500000000\",\"93237245787/1000000000000\",true],[\"2/25\",\"common\",\"195618665847/500000000000\",\"94468187903/250000000000\",true],[\"2/25\",\"quintet\",\"99904842273/1000000000000\",\"25921968683/250000000000\",true],[\"1/10\",\"common\",\"34349127403/100000000000\",\"155100283443/500000000000\",true],[\"1/10\",\"quintet\",\"10875213079/100000000000\",\"57483286093/500000000000\",true],[\"3/20\",\"common\",\"118943152353/500000000000\",\"57491007091/500000000000\",true],[\"3/20\",\"quintet\",\"131530901709/1000000000000\",\"147502997637/1000000000000\",true],[\"1/5\",\"common\",\"76113068167/500000000000\",\"0\",true],[\"1/5\",\"quintet\",\"155327237219/1000000000000\",\"94038344889/500000000000\",true],[\"1/4\",\"common\",\"42439455131/500000000000\",\"0\",true],[\"1/4\",\"quintet\",\"22523674229/125000000000\",\"11965954757/50000000000\",true],[\"3/10\",\"common\",\"33602059321/1000000000000\",\"0\",true],[\"3/10\",\"quintet\",\"206072235387/1000000000000\",\"34247056771/125000000000\",true],[\"2/5\",\"common\",\"0\",\"0\",false],[\"2/5\",\"quintet\",\"16274745179/62500000000\",\"2681962283/7812500000\",true],[\"1/2\",\"common\",\"0\",\"0\",false],[\"1/2\",\"quintet\",\"317060713611/1000000000000\",\"10315147257/25000000000\",true],[\"7/10\",\"common\",\"0\",\"0\",false],[\"7/10\",\"quintet\",\"215989089763/500000000000\",\"1/2\",true],[\"1\",\"common\",\"0\",\"0\",false],[\"1\",\"quintet\",\"295930458821/500000000000\",\"1/2\",false]]"
TILTS=[["1/100","common","144043794721/250000000000","1/2"],["1/100","quintet","14030722907/200000000000","149/50"],["1/50","common","68568019721/125000000000","1/2"],["1/50","quintet","7425747153/100000000000","297/100"],["3/100","common","521124171981/1000000000000","51/100"],["3/100","quintet","78446137419/1000000000000","74/25"],["1/25","common","61796702273/125000000000","51/100"],["1/25","quintet","82650503707/1000000000000","147/50"],["1/20","common","93531827773/200000000000","13/25"],["1/20","quintet","86903171999/1000000000000","293/100"],["3/50","common","17664888187/40000000000","13/25"],["3/50","quintet","5700005429/62500000000","73/25"],["2/25","common","195618665847/500000000000","27/50"],["2/25","quintet","99904842273/1000000000000","289/100"],["1/10","common","34349127403/100000000000","14/25"],["1/10","quintet","10875213079/100000000000","287/100"],["3/20","common","118943152353/500000000000","16/25"],["3/20","quintet","131530901709/1000000000000","283/100"],["1/5","common","76113068167/500000000000","3/4"],["1/5","quintet","155327237219/1000000000000","14/5"],["1/4","common","42439455131/500000000000","91/100"],["1/4","quintet","22523674229/125000000000","139/50"],["3/10","common","33602059321/1000000000000","117/100"],["3/10","quintet","206072235387/1000000000000","69/25"],["2/5","common","0","None"],["2/5","quintet","16274745179/62500000000","277/100"],["1/2","common","0","None"],["1/2","quintet","317060713611/1000000000000","281/100"],["7/10","common","0","None"],["7/10","quintet","215989089763/500000000000","299/100"],["1","common","0","None"],["1","quintet","295930458821/500000000000","173/50"]]

import json
from fractions import Fraction as F
from collections import Counter
from itertools import combinations,product
from functools import lru_cache
from sympy import Matrix,eye,zeros,Poly,Symbol
# Literal Pauli diagonal and ladder offdiagonal (no swap-matrix implementation).
I=eye(32)
def term(i,j):
 A=zeros(32)
 for s in range(32):
  a=(s>>i)&1;b=(s>>j)&1
  A[s,s]=1 if a==b else -1
  if a!=b:A[s^(1<<i)^(1<<j),s]=2
 return A
A=sum((term(i,j) for i,j in combinations([0,1,2],2)),zeros(32))
B=sum((term(i,j) for i,j in combinations([0,3,4],2)),zeros(32))
assert A*B!=B*A
assert (A+3*I).col_join(B+3*I).rank()==26
H=A+B
x=Symbol('x')
m={-6:6,-4:4,-2:2,0:8,2:2,4:4,6:6}
assert Poly(H.charpoly(x).as_expr(),x)==Poly(__import__('sympy').prod((x-v)**g for v,g in m.items()),x)
P=I
for v in m:
 if v!=-6:P=P*(H-v*I)/(-6-v)
assert P.rank()==6 and P.T==P and P*P==P
assert (A+3*I)*P==zeros(32) and (B+3*I)*P==zeros(32)
# S_total=5/2 completely symmetric subspace = normalized Dicke column per magnetization.
Q=Matrix(32,32,lambda s,t: F(1,__import__('math').comb(5,int(s).bit_count())) if int(s).bit_count()==int(t).bit_count() else 0)
assert Q*Q==Q and Q.rank()==6 and H*Q==6*Q
assert (H-6*I).rank()==26
assert P*Q==zeros(32)
# Complete spectral polynomial certificate via charpoly + symmetry.
for e in m:
 p=I
 for f in m:
  if f!=e:p=p*(H-f*I)/(e-f)
 assert p.rank()==m[e] and p*p==p
print('independent Pauli ladder matrix exact charpoly, all7 ranks, noncommutation and stacked kernel rank26, Dicke quintet rank6 PASS')
# Graph independently from honeycomb endpoints and incidences, then induced graph cliques.
for L in [3,4,5,7,9]:
 E={}
 for i,j,k in product(range(L),range(L),range(3)):
  dx,dy=[(0,0),(-1,0),(0,-1)][k]
  E[i,j,k]=frozenset([(0,i,j),(1,(i+dx)%L,(j+dy)%L)])
 # incidence dictionary from endpoint labels, preserve all physical triangles.
 inc={}
 for s,ends in E.items():
  for v in ends:inc.setdefault(v,set()).add(s)
 assert len(inc)==2*L*L and all(len(v)==3 for v in inc.values())
 ec=Counter(frozenset(pair) for t in inc.values() for pair in combinations(t,2))
 assert len(ec)==6*L*L and set(ec.values())=={1}
 site=Counter();bond=Counter()
 for s,ends in E.items():
  U,V=map(inc.__getitem__,ends);assert U&V=={s}
  site.update(U|V)
  bond.update(frozenset(pair) for t in [U,V] for pair in combinations(t,2))
 assert set(site.values())=={5} and set(bond.values())=={3} and set(bond)==set(ec)
print('independent 5 torus incidence site5 and bond3 exact PASS')
# Alternate positive Taylor exponential, directed log interval with 80 terms.
D=1<<170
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
 a,b=calc(x);c,d=calc(F(2))
 return a+k*c,b+k*d
def linsum(terms):
 lo=hi=0
 for t,c in terms:
  a,b=logb(F(t));lo+=min(c*a,c*b);hi+=max(c*a,c*b)
 return lo,hi
A0=linsum([(10,F(2,3)),(13,-F(1,3)),(F(13,5),F(1,6)),(F(7,2),F(1,3)),(F(13,4),-F(1,9))])
B0=linsum([(13,F(2,3)),(F(13,5),-F(1,3)),(F(13,4),F(2,9))])
U=F('-.4339677')
assert -2-6*U==F('.6038062') and U+F(1,2)==F('.0660323')
rows=json.loads(ROWS);tilts=TILTS
def rounddn(x):return F(x*10**12//1,10**12)
def roundup(x):return -rounddn(-x)
wins=Counter();res=0
for (T,k,v,old,win),(T2,k2,v2,a) in zip(rows,tilts):
 assert (T,k,v)==(T2,k2,v2)
 T=F(T);v=F(v);o=F(old);isP=k=='common'
 if a=="None":
  assert isP and v==0 and -F(1,3)-T/5*2*logb(F(2))[0]<U
 else:
  a=F(a)
  # Keep degeneracies when the shifted eigenvalues coincide.
  L=[(F(e,4)+(a if e==-6 and isP else -a if e==6 and not isP else 0),g) for e,g in m.items()]
  Lmin=min(e for e,g in L)
  Z=sum(g*eneg(5*(e-Lmin)/(3*T))[1] for e,g in L)
  part=Lmin/3-T*logb(Z)[1]/5
  b=3*(part-U)/a
  assert v==(rounddn(b) if isP else roundup(-b))
 pri=[(F('1.314533591589'),F('2.0475')),(F('1.237910561529'),F('1.8675')),(F('1.144197837812'),F('1.6425')),(A0[1],B0[0]),(logb(F(2))[1],F(0))]
 e=min([F(0)]+[(U+T*A)/(1-T*B) for A,B in pri if 1-T*B>0])
 ov=max(F(0),-2-6*e) if isP else min(F(1),e+F(1,2))
 assert o==(rounddn(ov) if isP else roundup(ov))
 w=v>ov if isP else v<ov
 assert w==win
 wins[k]+=int(w);res+=int(isP and v>0 and ov==0)
assert wins=={'common':7,'quintet':15} and res==3
print('all32 alternate directed tilt and prior comparisons; 22 wins, 3 rescues, 10 nonwins PASS')
