from pathlib import Path
from fractions import Fraction as F
import json,itertools
import sympy as sp
p=json.load(open('inherited.json'));q=json.load(open('cross-moments.json'))
G=sp.zeros(6);T=sp.zeros(6);S=sp.zeros(6)
for i in range(3):
 for j in range(3):G[i,j]=int(p['oldPencil']['G'][i][j]);T[i,j]=int(p['oldPencil']['T'][i][j])
S[0,0]=int(p['parent']['S'])
m={r:list(map(int,p['moments'][str(r)])) for r in (5,6,7)}
for r in (5,6,7):assert m[r][2]==m[r][6]
def put(A,i,j,x):A[i,j]=A[j,i]=x
# Inherited base and correction relationships, no new rank8 enumeration.
D=65536;k5,k7,k6=-1177,-947,-1197
for i,r in enumerate((5,6,7),3):
 g1,g2,h1,h2,s1,s2,c=m[r];G[i,i]=g2;T[i,i]=h2;S[i,i]=s2
put(G,0,3,D*m[5][0]+k5*m[5][1]);put(G,0,4,m[6][0]+k6*m[6][1]);put(G,0,5,m[7][0]+k7*m[7][1])
t45,t56,t67=map(int,[q['T45'],q['T56'],q['T67']]);assert [t45,t56,t67]==list(map(int,q['reverse']))
for i,j,x in [(2,3,t45),(3,4,t56),(4,5,t67)]:put(T,i,j,x)
put(T,0,3,D*m[5][2]+k5*m[5][3]+k6*t56)
put(T,0,4,m[6][2]+k6*m[6][3])
put(T,0,5,m[7][2]+k7*m[7][3]+k6*t67)
expected=[55030,328500,1560534,6237090,21830340,68596440]
for j,rr in enumerate(q['ranks']):
 r=rr['rank'];assert r==j+2 and int(rr['rows'])==expected[j]
 for i in range(2):
  x=int(rr['S0C'][i]);assert not x or abs(r-(i+3))<=1;S[0,i+1]+=x;S[i+1,0]+=x
 for i in range(5):
  for j in range(i,5):
   x=int(rr['S'][i][j])
   assert not x or (j-i<=2 and abs(r-i-3)<=1 and abs(r-j-3)<=1 and (i<2 or i!=j))
   S[i+1,j+1]+=x
   if i!=j:S[j+1,i+1]+=x
put(S,0,3,D*m[5][4]+k5*m[5][5]+k7*S[3,5]+k6*S[3,4])
put(S,0,4,m[6][4]+k6*m[6][5])
put(S,0,5,m[7][4]+k7*m[7][5]+k6*S[4,5])
assert G==G.T and T==T.T and S==S.T
proof={}
for name,A,strict in [('G',G,True),('S',S,False)]:
 for size in range(1,7):
  for idx in itertools.combinations(range(6),size):
   z=A.extract(idx,idx).det();assert z>0 if strict else z>=0
   proof[f'{name}:{idx}']=str(z)
def score(a):
 z=sp.Matrix(a);N=int((z.T*G*z)[0]);M=int((z.T*T*z)[0]);H2=int((z.T*S*z)[0]);assert N>0 and N*H2>=M*M
 E=F(M,4*N);V=F(N*H2-M*M,16*N*N);u=-((-E.numerator*10**12)//E.denominator)
 return dict(coeff=a,N=str(N),M=str(M),S=str(H2),E=str(E),V=str(V),upperTicks=u,E_display=float(E),V_display=float(V))
old=score([1,2152,-1483,0,0,0]);assert all(old[k]==p['oldJoint'][k] for k in ('N','M','E','upperTicks'))
# Exact characteristic polynomial, independently expand determinant by permutation (6!=720)
x=sp.Symbol('x')
A=T-x*G;poly=sp.Poly(A.det(method='berkowitz'),x,domain=sp.QQ)
cof=[sp.Poly((-1)**j*A.minor_submatrix(0,j).det(method='berkowitz'),x,domain=sp.QQ) for j in range(6)]
def ff(x):return F(int(sp.numer(x)),int(sp.denom(x)))
roots=poly.intervals();assert sum(k for _,k in roots)==6 and roots[0][1]==1
(lo,hi)=map(ff,roots[0][0])
def irange(P,a,b):
 z=(F(0),F(0))
 for c in P.all_coeffs():
  v=[u*w for u in z for w in (a,b)];z=(min(v)+ff(c),max(v)+ff(c))
 return z
def ratio(a,b):
 if b[0]<=0<=b[1]:return None
 z=[u/v for u in a for v in b];return min(z),max(z)
def nearest(x):return (1 if x>=0 else -1)*((2*abs(x.numerator)+x.denominator)//(2*x.denominator))
for step in range(257):
 den=irange(cof[0],lo,hi);iv=[ratio(irange(z,lo,hi),den) for z in cof[1:]]
 if all(r is not None and nearest(r[0])==nearest(r[1]) for r in iv):
  coeff=[1]+[nearest(r[0]) for r in iv];break
 assert step<256
 mid=(lo+hi)/2
 if poly.eval(sp.Rational(mid.numerator,mid.denominator))==0:lo=hi=mid
 elif poly.count_roots(sp.Rational(lo.numerator,lo.denominator),sp.Rational(mid.numerator,mid.denominator)):hi=mid
 else:lo=mid
assert all(-16384<=z<=16384 for z in coeff[1:])
new=score(coeff)
gain=F(old['E'])-F(new['E']);dg=old['upperTicks']-new['upperTicks'];vo=F(old['V']);vn=F(new['V'])
out=dict(G=[[str(G[i,j]) for j in range(6)] for i in range(6)],T=[[str(T[i,j]) for j in range(6)] for i in range(6)],S=[[str(S[i,j]) for j in range(6)] for i in range(6)],minors=proof,old=old,new=new,polynomial=list(map(str,poly.all_coeffs())),cofactors=[list(map(str,c.all_coeffs())) for c in cof],lowest_interval=list(map(str,(lo,hi))),bisections=step,ratio_intervals=[[str(v) for v in r] for r in iv],gain=str(gain),directed_gain_ticks=dg,material=gain>=F(5,1000) and dg>=5000000000,variance_no_higher=vn<=vo,variance_stretch25=vn<=F(3,4)*vo)
Path('peer-pencil.json').write_text(json.dumps(out,indent=2)+'\n')
print('root exact',coeff,new['upperTicks'],'gain',float(gain),'variance',old['V_display'],new['V_display'])
