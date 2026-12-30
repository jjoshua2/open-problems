import json,itertools
from fractions import Fraction as F
import sympy as sp
p=json.load(open('inherited.json'));q=json.load(open('cross-moments.json'))
G=[[0]*6 for _ in range(6)];T=[[0]*6 for _ in range(6)];S=[[0]*6 for _ in range(6)]
for i in range(3):
 for j in range(3):G[i][j]=int(p['oldPencil']['G'][i][j]);T[i][j]=int(p['oldPencil']['T'][i][j])
S[0][0]=int(p['parent']['S'])
mom={r:list(map(int,p['moments'][str(r)])) for r in (5,6,7)}
for r in (5,6,7):assert mom[r][2]==mom[r][6]
def sets(a,i,j,v):a[i][j]=a[j][i]=v
g5,g55,h5,h55,s5,s55,_=mom[5];g6,g66,h6,h66,s6,s66,_=mom[6];g7,g77,h7,h77,s7,s77,_=mom[7]
sets(G,0,3,65536*g5-1177*g55);sets(G,0,4,g6-1197*g66);sets(G,0,5,g7-947*g77)
for i,r in enumerate((5,6,7),3):G[i][i]=mom[r][1];T[i][i]=mom[r][3];S[i][i]=mom[r][5]
t45,t56,t67=[int(q[k]) for k in ('T45','T56','T67')];assert [t45,t56,t67]==list(map(int,q['reverse']))
sets(T,2,3,t45);sets(T,3,4,t56);sets(T,4,5,t67)
sets(T,0,3,65536*h5-1177*h55-1197*t56);sets(T,0,4,h6-1197*h66);sets(T,0,5,h7-947*h77-1197*t67)
ss=[[0]*5 for _ in range(5)];s0=[0,0]
expected={2:55030,3:328500,4:1560534,5:6237090,6:21830340,7:68596440}
for rr in q['ranks']:
 r=rr['rank'];assert rr['rows']==expected[r];a=list(map(int,rr['S0C']))
 for i in range(2):s0[i]+=a[i];assert not a[i] or abs(r-(i+3))<=1
 for i in range(5):
  for j in range(5):
   c=int(rr['S'][i][j]);assert not c or (j>=i and j-i<=2 and abs(r-(i+3))<=1 and abs(r-(j+3))<=1 and (i<2 or j>i));ss[i][j]+=c
for i in range(2):sets(S,0,i+1,s0[i]);S[i+1][i+1]=ss[i][i]
for i in range(5):
 for j in range(i+1,5):sets(S,i+1,j+1,ss[i][j])
sets(S,0,3,65536*s5-1177*s55-947*S[3][5]-1197*S[3][4]);sets(S,0,4,s6-1197*s66);sets(S,0,5,s7-947*s77-1197*S[4][5])
g,t,s=map(sp.Matrix,(G,T,S))
def minors(A,strict):
 out={}
 for n in range(1,7):
  for ix in itertools.combinations(range(6),n):
   m=int(A.extract(ix,ix).det());assert m>0 if strict else m>=0,(ix,m)
   out[str(ix)]=str(m)
 return out
proof={'G_minors':minors(g,True),'S_minors':minors(s,False)}
def score(a):
 def quad(M):return sum(a[i]*M[i][j]*a[j] for i in range(6) for j in range(6))
 n,m,z=quad(G),quad(T),quad(S);assert n>0 and n*z-m*m>=0
 E=F(m,4*n);V=F(n*z-m*m,16*n*n);u=-((-E.numerator*10**12)//E.denominator);lo=E.numerator*10**12//E.denominator
 return {'coeff':a,'N':str(n),'M':str(m),'S':str(z),'E':str(E),'V':str(V),'E_display':float(E),'V_display':float(V),'upperTicks':u,'floorTicks':lo}
old=score([1,2152,-1483,0,0,0]);assert old['N']==p['oldJoint']['N'] and old['M']==p['oldJoint']['M'] and old['E']==p['oldJoint']['E'] and old['upperTicks']==-22557245919697
json.dump({'G':[[str(x) for x in row] for row in G],'T':[[str(x) for x in row] for row in T],'S':[[str(x) for x in row] for row in S],'proof':proof,'retrospective_joint':old},open('pencil.json','w'),indent=2)
print('Full physical G/T/S positive Gram and retrospective exact parent frozen',old['E_display'],old['V_display'],flush=True)
def f(r):return F(int(sp.numer(r)),int(sp.denom(r)))
def nearest(v):return (1 if v>=0 else -1)*((2*abs(v.numerator)+v.denominator)//(2*v.denominator))
def prod(A,B):
 v=[x*y for x in A for y in B];return min(v),max(v)
def evalint(poly,iv):
 val=(F(0),F(0))
 for co in poly.all_coeffs():
  a,b=prod(val,iv);c=f(co);val=a+c,b+c
 return val
def ratioint(a,b):
 if b[0]<=0<=b[1]:return None
 z=[x/y for x in a for y in b];return min(z),max(z)
x=sp.Symbol('lambda')
A=t-x*g;poly=sp.Poly(A.det(method='domain-ge'),x,domain=sp.QQ)
cof=[]
for j in range(6):cof.append(sp.Poly((-1)**j*A.minor_submatrix(0,j).det(method='domain-ge'),x,domain=sp.QQ))
roots=poly.intervals();assert sum(m for _,m in roots)==6
(lo,hi),multi=roots[0];lo,hi=f(lo),f(hi);start=(str(lo),str(hi))
res={'retrospective_joint':old,'rootStart':start,'polynomial':[str(z) for z in poly.all_coeffs()],'cofactors':[[str(z) for z in co.all_coeffs()] for co in cof]}
if multi!=1:
 res['status']='coefficient-guard-nonwin';res['reason']='smallest root multiple'
else:
 coeff=None
 for j in range(257):
  iv=(lo,hi);db=evalint(cof[0],iv);rb=[ratioint(evalint(c,iv),db) for c in cof[1:]]
  if all(r is not None and nearest(r[0])==nearest(r[1]) for r in rb):
   coeff=[nearest(r[0]) for r in rb];break
  if j==256 or lo==hi:break
  mid=(lo+hi)/2;sv=sp.Rational(mid.numerator,mid.denominator)
  if poly.eval(sv)==0:lo=hi=mid
  elif poly.count_roots(sp.Rational(lo.numerator,lo.denominator),sv):hi=mid
  else:lo=mid
 res.update(rootInterval=[str(lo),str(hi)],bisections=j,denInterval=[str(z) for z in db],ratioIntervals=[None if r is None else [str(v) for v in r] for r in rb])
 if coeff is None or any(not(-16384<=k<=16384) for k in coeff):
  res['status']='coefficient-guard-nonwin';res['reason']='unresolved or out of fixed range'
 else:
  c=score([1]+coeff);gain=F(old['E'])-F(c['E']);dg=old['upperTicks']-c['upperTicks'];Vold=F(old['V']);Vnew=F(c['V'])
  res.update(candidate=c,gainExact=str(gain),gainDisplay=float(gain),directedGainTicks=dg,material=bool(gain>=F(5,1000) and dg>=5000000000),varianceNoHigher=bool(Vnew<=Vold),varianceStretch25=bool(Vnew<=F(3,4)*Vold),varianceReduction=str(1-Vnew/Vold) if Vold else None)
  res['status']='pass' if res['material'] else 'material-nonwin'
json.dump(res,open('optimization.json','w'),indent=2)
print('Sole coefficient and outcome',res.get('candidate',{}).get('coeff'),res.get('gainDisplay'),res['status'],flush=True)
