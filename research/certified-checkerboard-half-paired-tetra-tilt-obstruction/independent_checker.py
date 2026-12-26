ROWS="[[\"1/100\",\"127394567409/250000000000\",\"1\",\"510066741169/1000000000000\",\"1\",\"-255493061443/1000000000000\",\"-254540076901/1000000000000\",\"-2545400769/10000000000\"],[\"1/20\",\"232815057079/500000000000\",\"19/20\",\"470534312027/1000000000000\",\"19/20\",\"-17341581701/62500000000\",\"-68175096137/250000000000\",\"-272700384547/1000000000000\"],[\"1/10\",\"81700955671/200000000000\",\"19/20\",\"414210611767/1000000000000\",\"19/20\",\"-304930614433/1000000000000\",\"-1153911539/3906250000\",\"-295401353983/1000000000000\"],[\"1/5\",\"284872225459/1000000000000\",\"19/20\",\"294901357711/1000000000000\",\"19/20\",\"-89965307231/250000000000\",\"-68183774801/200000000000\",\"-85229718501/250000000000\"],[\"3/10\",\"161883344653/1000000000000\",\"1\",\"44028349083/250000000000\",\"21/20\",\"-414791910783/1000000000000\",\"-3097223901/8000000000\",\"-48394123453/125000000000\"],[\"2/5\",\"223275123/4000000000\",\"5/4\",\"76592179021/1000000000000\",\"27/20\",\"-5871562249/12500000000\",\"-217344255663/500000000000\",\"-17387540453/40000000000\"],[\"9/20\",\"2965952027/200000000000\",\"8/5\",\"19857110601/500000000000\",\"7/4\",\"-49719638417/100000000000\",\"-91801571021/200000000000\",\"-896499717/1953125000\"],[\"23/50\",\"4066524331/500000000000\",\"7/4\",\"16804813437/500000000000\",\"37/20\",\"-502691515253/1000000000000\",\"-231957856993/500000000000\",\"-92783142797/200000000000\"],[\"47/100\",\"280362057/125000000000\",\"21/10\",\"13972927007/500000000000\",\"2\",\"-127046757129/250000000000\",\"-29302377373/62500000000\",\"-468838037967/1000000000000\"],[\"12/25\",\"0\",\"None\",\"22727844849/1000000000000\",\"43/20\",\"-256841486421/500000000000\",\"-473774721081/1000000000000\",\"-11844368027/25000000000\"],[\"49/100\",\"0\",\"None\",\"17960897779/1000000000000\",\"47/20\",\"-519179400291/1000000000000\",\"-239362824801/500000000000\",\"-478725649601/1000000000000\"],[\"1/2\",\"0\",\"None\",\"6824569333/500000000000\",\"13/5\",\"-131169091503/250000000000\",\"-96738140663/200000000000\",\"-241845351657/500000000000\"],[\"51/100\",\"0\",\"None\",\"392062181/40000000000\",\"29/10\",\"-265086964063/500000000000\",\"-122167439161/250000000000\",\"-488669756643/1000000000000\"],[\"13/25\",\"0\",\"None\",\"6441634223/1000000000000\",\"67/20\",\"-535672147603/1000000000000\",\"-123415669911/250000000000\",\"-493662679643/1000000000000\"],[\"53/100\",\"0\",\"None\",\"903400951/250000000000\",\"41/10\",\"-270585544059/500000000000\",\"-99733867777/200000000000\",\"-124667334721/250000000000\"],[\"27/50\",\"0\",\"None\",\"88948563/62500000000\",\"11/2\",\"-546670815899/1000000000000\",\"-62961199779/125000000000\",\"-503689598231/1000000000000\"],[\"11/20\",\"0\",\"None\",\"145386513/1000000000000\",\"15\",\"-138042849889/250000000000\",\"-508723319519/1000000000000\",\"-254361659759/500000000000\"],[\"14/25\",\"0\",\"None\",\"0\",\"None\",\"-557672909911/1000000000000\",\"-256885181571/500000000000\",\"-513770363141/1000000000000\"],[\"57/100\",\"0\",\"None\",\"0\",\"None\",\"-281587709909/500000000000\",\"-259415294289/500000000000\",\"-518830588577/1000000000000\"],[\"29/50\",\"0\",\"None\",\"0\",\"None\",\"-568679003977/1000000000000\",\"-523903854829/1000000000000\",\"-130975963707/250000000000\"],[\"3/5\",\"0\",\"None\",\"0\",\"None\",\"-72461212743/125000000000\",\"-33380559103/62500000000\",\"-534088945647/1000000000000\"],[\"13/20\",\"0\",\"None\",\"0\",\"None\",\"-607240747259/1000000000000\",\"-559770071429/1000000000000\",\"-139942517857/250000000000\"]]"

from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
from functools import lru_cache
from math import isqrt
import json,sympy as sy
# literal Pauli action with exact orthogonal kernel projection by Gram basis:
x=sy.Symbol('x')
blocks=[]
for nup in range(4):
 states=[s for s in range(128) if s.bit_count()==nup];dim=len(states);idx={s:i for i,s in enumerate(states)};I=sy.eye(dim)
 def tetra(T):
  H=sy.zeros(dim)
  for i,j in combinations(T,2):
   for s,k in idx.items():
    aligned=(s>>i&1)==(s>>j&1);H[k,k]+=1 if aligned else -1
    if not aligned:H[idx[s^(1<<i)^(1<<j)],k]+=2
  N=(H+6*I).nullspace()
  P=sy.zeros(dim) if not N else (lambda K:K*(K.T*K).inv()*K.T)(sy.Matrix.hstack(*N))
  assert P==((H+2*I)*(H-6*I))/48 and P*P==P and P.T==P
  return H,P
 H1,P1=tetra((0,1,2,3));H2,P2=tetra((0,4,5,6))
 A=P1+P2;H=(H1+H2)/4
 Q=(I-2*A)*(I-A)*(I-sy.Rational(2,3)*A)
 assert Q*Q==Q and Q.T==Q and A*Q==sy.zeros(dim) and Q.rank()+A.rank()==dim
 blocks.append((H,A,Q,dim))
assert sum(2*v[3] for v in blocks)==128
assert sum(2*v[2].rank() for v in blocks)==96
assert sum(2*v[1].rank() for v in blocks)==32
# Compute complete polynomial equality at 33 integer tilts: every x coefficient degree≤rank(A)=32.
# Formula obtained separately by outer spin resultant j_A,j_B and 2x2 mixed F=3/2.
def pred(a):
 p=(x+sy.Rational(3,2)-a/2)**8*(x+sy.Rational(5,2)-3*a/2)**8*(x+1)**24*(x-1)**24
 p*=(x*x-(a-1)*x-a/4-sy.Rational(3,4))**16
 high=Counter()
 for J in range(4):
  for F2 in {2*J+1,abs(2*J-1)}:
   j=sy.Rational(F2,2);E=sy.Rational(3,2)+(j*(j+1)-J*(J+1)-sy.Rational(3,4))/2
   high[E]+=F2+1
 for E,c in high.items():p*=(x-E)**c
 return sy.Poly(p,x)
for a0 in range(33):
 a=sy.Rational(a0);p=sy.Poly(1,x)
 for H,A,Q,n in blocks:p*=sy.Poly((H+a*A).charpoly(x).as_expr(),x)**2
 assert p==pred(a)
# Orthogonal compression QHQ on full block, remove exactly known zero complement multiplicity.
P=sy.Poly(1,x)
for H,A,Q,n in blocks:
 p=sy.Poly((Q*H*Q).charpoly(x).as_expr(),x).exquo(sy.Poly(x**A.rank(),x))
 P*=p**2
ker=[(F(-1),24),(-F(1,2),6),(-F(1,4),16),(F(0),4),(F(1,2),2),(F(1),24),(F(3,2),2),(F(2),4),(F(5,2),6),(F(3),8)]
assert P==sy.Poly(sy.prod((x-sy.Rational(e.numerator,e.denominator))**g for e,g in ker),x)
assert P.degree()==96
print('all-tilt polynomial interpolation 33 samples / rankA32 exact; independent Gram P0 and orthogonal QHQ compression rank96 PASS',flush=True)
# independent geometry: obtain adjacent tetra pair at each shared spin by reverse incidence.
for L in (4,6,8,10,12,14):
 vertices=list(product(range(L),repeat=2))
 quad={p:frozenset(((p[0]+i)%L,(p[1]+j)%L) for i,j in product([0,1],repeat=2)) for p in vertices if sum(p)%2==0}
 At={s:[] for s in vertices}
 for p,q in quad.items():
  for s in q:At[s].append(p)
 assert all(len(v)==2 for v in At.values()) and len(quad)==L*L//2
 cov=Counter();B=Counter();C=Counter()
 for p,q in At.values():
  a,b=quad[p],quad[q];assert len(a&b)==1
  cov.update(a|b);B.update(frozenset(e) for t in [a,b] for e in combinations(t,2));C.update([p,q])
 physical=Counter(frozenset(e) for t in quad.values() for e in combinations(t,2))
 assert len(physical)==3*L*L and set(physical.values())=={1}
 assert set(cov.values())=={7} and set(B.values())=={4} and set(C.values())=={4} and set(B)==set(physical)
print('independent six tori reverse-incidence tetra pair coverage site7/bond4/tetra4 PASS')
# independent exact arithmetic.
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
def sb(a):return [(-F(3,2)+a,2),(-F(1,2),9),(F(3,2),5)]
sinf=sb(F(0))[1:]
def pb(a):
 # lower eigenvalues for full partition; tighter exact sqrt than author
 r=(a-F(1,2))**2+F(15,4);d=10**40
 l=F(isqrt(r*d*d//1),d);u=l+F(1,d)
 levels=[(-F(3,2)+a/2,8),(-F(5,2)+3*a/2,8),(-F(1),24),(F(1),24),((a-1-u)/2,16),((a-1+l)/2,16)]
 for J in range(4):
  for F2 in {2*J+1,abs(2*J-1)}:
   j=F(F2,2);E=F(3,2)+(j*(j+1)-J*(J+1)-F(3,4))/2
   levels.append((E,F2+1))
 assert sum(d for e,d in levels)==128
 return levels
def bounds(T,L,C,d):
 m=min(e for e,g in L)
 zl=sum(g*eneg(d*(e-m)/(C*T))[0] for e,g in L)
 zh=sum(g*eneg(d*(e-m)/(C*T))[1] for e,g in L)
 ll=logb(zl)[0];lh=logb(zh)[1]
 return m/C-T*lh/d,m/C-T*ll/d
U=F('-.510783873');assert -F(1,2)-2*U==F('.521567746')
wins=res=sf=pf=0
for ts,v1,a1,v2,a2,u1,l2,u2 in json.loads(ROWS):
 T=F(ts)
 s= bounds(T,sinf,2,4);p=bounds(T,ker,4,7)
 assert up(s[1])==F(u1) and dn(p[0])==F(l2) and up(p[1])==F(u2)
 if a1=='None':
  assert s[1]<U and F(v1)==0;sf+=1
 else:
  a=F(a1);assert dn(2*(bounds(T,sb(a),2,4)[0]-U)/a)==F(v1)>0
 if a2=='None':
  assert p[1]<U and F(v2)==0;pf+=1
 else:
  a=F(a2);assert dn(2*(bounds(T,pb(a),4,7)[0]-U)/a)==F(v2)>0
 wins+=F(v2)>F(v1);res+=F(v1)==0<F(v2)
assert (wins,res,sf,pf)==(17,8,13,5)
print('all22 alternate directed reference/ceiling rows exact, 17 gains/8 rescues/13 single +5 pair global tilt nonwins PASS')
