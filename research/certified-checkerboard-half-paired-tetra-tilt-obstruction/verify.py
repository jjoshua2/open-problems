from fractions import Fraction as F
from itertools import product
import json
# exp(-x) enclosure via x/2**k <= 1, alternating series then repeated squaring
def expneg(x):
 assert x>=0
 k=0
 while x>1:x/=2;k+=1
 t=F(1);a=t
 for j in range(1,42):
  t*= -x/j;a+=t
 b=a+t*(-x)/42
 lo,hi=a,b
 D=10**20
 lo=F(lo.numerator*D//lo.denominator,D);hi=F(-(-hi.numerator*D//hi.denominator),D)
 for _ in range(k):
  lo=F(lo.numerator**2*D//lo.denominator**2,D);hi=F(-(-hi.numerator**2*D//hi.denominator**2),D)
 return lo,hi
def logup(x):
 assert x>=1
 k=0
 while x>2:x/=2;k+=1
 def au(x):
  z=(x-1)/(x+1);s=sum(2*z**(2*j+1)/(2*j+1)for j in range(40))
  return s+2*z**81/(81*(1-z*z))
 return au(x)+k*au(F(2))
def up(x):
 return F(-(-x.numerator*10**12//x.denominator),10**12)
def dn(x):return -up(-x)
def levels(g):return [-F(3,8)-3*g/4,F(1,8)-3*g/4,-F(5,8)+3*g/4,F(3,8)+3*g/4]
def lowerf(g,T,a,index):
 e=levels(g);e[index]+=a
 m=min(e);z=sum(k*expneg(4*(x-m)/T)[1]for k,x in zip([2,6,3,5],e));return m-T/4*logup(z)


from math import isqrt
def sqrtlow(x):
 D=10**16;return F(isqrt(x.numerator*D*D//x.denominator),D)
def sqrtup(x):
 v=sqrtlow(x);return v if v*v==x else v+F(1,10**16)
U=F('-.510783873')
def en_pair(a):
 x=(a-F(1,2))**2+F(15,4)
 # lower eigen bounds (shifted by a)
 p=[(-F(3,2)+a/2,8),(-F(5,2)+3*a/2,8),(-F(1),16)]
 p += [(F(-1),8),(F(1),24),((a-1-sqrtup(x))/2,16),((a-1+sqrtlow(x))/2,16)]
 for j in range(4):
  for z in set([2*j+1,abs(2*j-1)]):
   f=F(z,2);p.append((F(3,2)+F(1,2)*(f*(f+1)-j*(j+1)-F(3,4)),z+1))
 assert sum(d for e,d in p)==128
 return p
pairinf=[(-F(1),24),(-F(1,2),6),(F(-1,4),16),(F(0),4),(F(1,2),2),(F(1),24),(F(3,2),2),(F(2),4),(F(5,2),6),(F(3),8)]
assert sum(d for e,d in pairinf)==96
def en_single(a):return [(-F(3,2)+a,2),(-F(1,2),9),(F(3,2),5)]
singleinf=en_single(F(0))[1:]
def fl(T,rows,C,d):
 m=min(e for e,n in rows);Z=sum(n*expneg(d*(e-m)/(C*T))[1]for e,n in rows)
 return m/C-T/d*logup(Z)
def loglo(x):
 assert x>=1;k=0
 while x>2:x/=2;k+=1
 def au(x):
  z=(x-1)/(x+1);return sum(2*z**(2*j+1)/(2*j+1)for j in range(40))
 return au(x)+k*au(F(2))
def fu(T,rows,C,d):
 m=min(e for e,n in rows);Z=sum(n*expneg(d*(e-m)/(C*T))[0]for e,n in rows)
 return m/C-T/d*loglo(Z)

# Literal exact square crossed plaquette and adjacent-tetra cover.
from collections import Counter
from itertools import combinations
for L in (4,6,8,12):
 S=list(product(range(L),repeat=2));tet=[frozenset(((x+i)%L,(y+j)%L)for i,j in product(range(2),repeat=2))for x,y in S if (x+y)%2==0]
 assert len(tet)==L*L//2
 cover=Counter(s for t in tet for s in t)
 assert set(cover.values())=={2} and len(cover)==L*L
 E=Counter(tuple(sorted(p))for t in tet for p in combinations(t,2))
 assert len(E)==3*L*L and set(E.values())=={1}
 pairs=[(t,u) for t,u in combinations(tet,2)if t&u]
 assert len(pairs)==L*L and all(len(t&u)==1 for t,u in pairs)
 sites=Counter();bonds=Counter();tets=Counter()
 for t,u in pairs:
  sites.update(t|u);bonds.update(tuple(sorted(p))for v in (t,u)for p in combinations(v,2));tets.update([t,u])
 assert set(sites.values())=={7} and set(bonds.values())=={4} and set(bonds)==set(E) and set(tets.values())=={4}
# Independent exact H4/P0 matrices on seven spins. Fixed Mz block, double spin-flip sectors.
import sympy as sy
z=sy.Symbol('x')
def matrices(m):
 states=[s for s in range(128)if s.bit_count()==m];idx={s:i for i,s in enumerate(states)};n=len(states);I=sy.eye(n)
 def tetra(T):
  M=sy.zeros(n)
  for i,j in combinations(T,2):
   for s,k in idx.items():
    M[k,k]-=1
    t=s^((1<<i)|(1<<j))if((s>>i)^(s>>j))&1 else s
    M[idx[t],k]+=2
  return M
 H1=tetra((0,1,2,3));H2=tetra((0,4,5,6))
 P=lambda H:(H+2*I)*(H-6*I)/48
 A=P(H1)+P(H2)
 assert P(H1)*P(H1)==P(H1)and P(H2)*P(H2)==P(H2)
 K=sy.Matrix.hstack(*A.nullspace())if A.nullspace()else sy.zeros(n,0)
 assert A*K==sy.zeros(n,K.cols)
 H=(H1+H2)/4
 return H,A,K
blocks=[matrices(m)for m in range(4)]
assert sum(2*K.cols for H,A,K in blocks)==96
def perc(a):
 # analytic full polynomial from exact rational roots and mixed 2x2.
 a=sy.Rational(a.numerator,a.denominator)
 f=(z+sy.Rational(3,2)-a/2)**8*(z+sy.Rational(5,2)-3*a/2)**8*(z+1)**24*(z-1)**24
 # both mixed F=3/2: trace a−1 and determinant (a−3/4)(−1/4)−15/16 =−a/4−3/4
 f*= (z*z-(a-1)*z-a/4-sy.Rational(3,4))**16
 for j in range(4):
  for w in set([2*j+1,abs(2*j-1)]):
   ff=sy.Rational(w,2)
   E=sy.Rational(3,2)+(ff*(ff+1)-j*(j+1)-sy.Rational(3,4))/2
   f*=(z-E)**(w+1)
 return sy.Poly(f,z)
for a in (F(0),F(1,2),F(1),F(2),F(15)):
 pol=sy.Poly(1,z)
 for H,A,K in blocks:
  pol*=sy.Poly((H+sy.Rational(a.numerator,a.denominator)*A).charpoly(z).as_expr(),z)**2
 assert pol==perc(a)
pol=sy.Poly(1,z)
for H,A,K in blocks:
 if K.cols:
  HH=(K.T*K).inv()*K.T*H*K;pol*=sy.Poly(HH.charpoly(z).as_expr(),z)**2
assert pol==sy.Poly(sy.prod((z-sy.Rational(e.numerator,e.denominator))**d for e,d in pairinf),z)
# Frozen rows incl exact all-tilt obstruction; selected coefficients not claimed optimal.
ROWS=[["1/100","127394567409/250000000000","1","510066741169/1000000000000","1","-255493061443/1000000000000","-254540076901/1000000000000","-2545400769/10000000000"],["1/20","232815057079/500000000000","19/20","470534312027/1000000000000","19/20","-17341581701/62500000000","-68175096137/250000000000","-272700384547/1000000000000"],["1/10","81700955671/200000000000","19/20","414210611767/1000000000000","19/20","-304930614433/1000000000000","-1153911539/3906250000","-295401353983/1000000000000"],["1/5","284872225459/1000000000000","19/20","294901357711/1000000000000","19/20","-89965307231/250000000000","-68183774801/200000000000","-85229718501/250000000000"],["3/10","161883344653/1000000000000","1","44028349083/250000000000","21/20","-414791910783/1000000000000","-3097223901/8000000000","-48394123453/125000000000"],["2/5","223275123/4000000000","5/4","76592179021/1000000000000","27/20","-5871562249/12500000000","-217344255663/500000000000","-17387540453/40000000000"],["9/20","2965952027/200000000000","8/5","19857110601/500000000000","7/4","-49719638417/100000000000","-91801571021/200000000000","-896499717/1953125000"],["23/50","4066524331/500000000000","7/4","16804813437/500000000000","37/20","-502691515253/1000000000000","-231957856993/500000000000","-92783142797/200000000000"],["47/100","280362057/125000000000","21/10","13972927007/500000000000","2","-127046757129/250000000000","-29302377373/62500000000","-468838037967/1000000000000"],["12/25","0","None","22727844849/1000000000000","43/20","-256841486421/500000000000","-473774721081/1000000000000","-11844368027/25000000000"],["49/100","0","None","17960897779/1000000000000","47/20","-519179400291/1000000000000","-239362824801/500000000000","-478725649601/1000000000000"],["1/2","0","None","6824569333/500000000000","13/5","-131169091503/250000000000","-96738140663/200000000000","-241845351657/500000000000"],["51/100","0","None","392062181/40000000000","29/10","-265086964063/500000000000","-122167439161/250000000000","-488669756643/1000000000000"],["13/25","0","None","6441634223/1000000000000","67/20","-535672147603/1000000000000","-123415669911/250000000000","-493662679643/1000000000000"],["53/100","0","None","903400951/250000000000","41/10","-270585544059/500000000000","-99733867777/200000000000","-124667334721/250000000000"],["27/50","0","None","88948563/62500000000","11/2","-546670815899/1000000000000","-62961199779/125000000000","-503689598231/1000000000000"],["11/20","0","None","145386513/1000000000000","15","-138042849889/250000000000","-508723319519/1000000000000","-254361659759/500000000000"],["14/25","0","None","0","None","-557672909911/1000000000000","-256885181571/500000000000","-513770363141/1000000000000"],["57/100","0","None","0","None","-281587709909/500000000000","-259415294289/500000000000","-518830588577/1000000000000"],["29/50","0","None","0","None","-568679003977/1000000000000","-523903854829/1000000000000","-130975963707/250000000000"],["3/5","0","None","0","None","-72461212743/125000000000","-33380559103/62500000000","-534088945647/1000000000000"],["13/20","0","None","0","None","-607240747259/1000000000000","-559770071429/1000000000000","-139942517857/250000000000"]]
wins=rescues=singlefail=pairfail=0
for ts,v1,a1,v2,a2,u1,l2,u2 in ROWS:
 T=F(ts)
 ss=fu(T,singleinf,2,4);pp=fl(T,pairinf,4,7);pq=fu(T,pairinf,4,7)
 assert F(u1)==up(ss) and F(l2)==dn(pp) and F(u2)==up(pq)
 if a1=='None':
  assert F(v1)==0 and ss<U;singlefail+=1
 else:
  a=F(a1);assert F(v1)==dn(2*(fl(T,en_single(a),2,4)-U)/a)>0
 if a2=='None':
  assert F(v2)==0 and pq<U;pairfail+=1
 else:
  a=F(a2);assert F(v2)==dn(2*(fl(T,en_pair(a),4,7)-U)/a)>0
 wins+=F(v2)>F(v1);rescues+=F(v1)==0<F(v2)
assert (wins,rescues,singlefail,pairfail)==(17,8,13,5)
print('PASS literal four crossed-square tori; full 128-state spectral charpoly five tilts, compressed rank96 exact; all22 rows; 17 improvements incl 8 rescues; 13 single +5 pair global tilt nonwins')
