from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from math import gcd,lcm
import json
A=Path('../ap16_coupled_shift_residual')
p=json.loads(Path('../ap16_coupled_peer/peer-pencil.json').read_text())
pa=json.loads(Path('../ap16_coupled_residual/pencil.json').read_text())
o=json.loads(Path('../ap16_coupled_residual/optimization.json').read_text())
assert all(p[k]==pa[k] for k in ('G','T','S'))
G,T,S=[[[int(v) for v in r] for r in p[k]] for k in ('G','T','S')]
old,sparent=p['old'],p['new']
for k in ('coeff','N','M','S','E','V','upperTicks'):
 assert sparent[k]==o['candidate'][k] and old[k]==o['retrospective_joint'][k]
P,Q=int(sparent['M']),int(sparent['N'])
assert Q>0 and F(P,4*Q)==F(sparent['E'])
R=[[Q*Q*S[i][j]-2*P*Q*T[i][j]+P*P*G[i][j] for j in range(6)] for i in range(6)]
def det(m):
 a=[list(x) for x in m];n=len(a);sgn=1;d=1
 if not n:return 1
 for k in range(n-1):
  if a[k][k]==0:
   z=next((i for i in range(k+1,n) if a[i][k]),None)
   if z is None:return 0
   a[k],a[z]=a[z],a[k];sgn=-sgn
  b=a[k][k]
  for i in range(k+1,n):
   for j in range(k+1,n):
    v=a[i][j]*b-a[i][k]*a[k][j]
    assert v%d==0;a[i][j]=v//d
  for i in range(k+1,n):a[i][k]=0
  d=b
 return sgn*a[-1][-1]
minors={}
for name,Z in [('G',G),('S',S),('R',R)]:
 assert Z==list(map(list,zip(*Z)));m={}
 for n in range(1,7):
  for ix in combinations(range(6),n):
   v=det([[Z[i][j] for j in ix] for i in ix]);assert v>0 if name=='G' else v>=0
   m[str(ix)]=str(v)
 assert len(m)==63;minors[name]=m
assert T==list(map(list,zip(*T)))
# Independent polynomial reconstruction using integer Bareiss at n+1 exact points
# and Newton forward-difference interpolation (ascending coefficient order).
def trim(p):
 p=list(p)
 while p and not p[-1]:p.pop()
 return p
def add(a,b):
 c=[F(0)]*max(len(a),len(b))
 for i,v in enumerate(a):c[i]+=v
 for i,v in enumerate(b):c[i]+=v
 return trim(c)
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,v in enumerate(a):
  for j,w in enumerate(b):c[i+j]+=v*w
 return trim(c)
def scl(a,t):return trim([t*v for v in a])
def val(a,z):
 n=F(0)
 for c in reversed(a):n=n*z+c
 return n
def interp(points):
 cur=list(map(F,points));b=[F(1)];p=[]
 for i in range(len(points)):
  p=add(p,scl(b,cur[0]))
  cur=[y-x for x,y in zip(cur,cur[1:])]
  b=scl(mul(b,[-F(i),F(1)]),F(1,i+1))
 assert all(val(p,i)==v for i,v in enumerate(points))
 assert all(x.denominator==1 for x in p)
 return [int(x) for x in p]
def mat(t):return [[R[i][j]-t*G[i][j] for j in range(6)] for i in range(6)]
poly=interp([det(mat(t)) for t in range(7)]);assert len(poly)==7 and poly[-1]==det(G)>0
cofs=[]
for j in range(6):
 def at(t):
  z=mat(t);return (-1)**j*det([[z[i][k] for k in range(6) if k!=j] for i in range(1,6)])
 c=interp([at(t) for t in range(6)]);assert val(c,-1)==at(-1);cofs.append(c)
assert val(poly,-1)==det(mat(-1))
# Independent exact Sturm sequence, primitive positive rescaling to reduce arithmetic.
def prim(a):
 a=trim(a)
 if not a:return []
 D=lcm(*(F(x).denominator for x in a));z=[int(F(x)*D) for x in a]
 d=gcd(*z);return [x//d for x in z]
def rem(a,b):
 a=list(map(F,a));b=list(map(F,b))
 while a and len(a)>=len(b):
  t=a[-1]/b[-1];k=len(a)-len(b)
  for j,x in enumerate(b):a[k+j]-=t*x
  a=trim(a)
 return a
seq=[prim(poly),prim([i*poly[i] for i in range(1,len(poly))])]
while True:
 r=prim([-v for v in rem(seq[-2],seq[-1])])
 if not r:break
 seq.append(r)
assert len(seq[-1])==1 # all roots simple in this actual pencil
sgn=lambda x:(x>0)-(x<0)
def variations(z):
 if z=='-inf':s=[sgn(x[-1])*(-1)**(len(x)-1) for x in seq]
 elif z=='+inf':s=[sgn(x[-1]) for x in seq]
 else:s=[sgn(val(x,z)) for x in seq]
 s=[x for x in s if x];return sum(a!=b for a,b in zip(s,s[1:]))
assert variations('-inf')-variations('+inf')==6 and variations('-inf')-variations(F(0))==0 and val(poly,0)!=0
c=json.loads((A/'candidate.json').read_text())
assert [str(x) for x in reversed(poly)]==c['polynomial']
assert [[str(x) for x in reversed(p)] for p in cofs]==c['cofactors']
assert c['status']=='candidate-frozen' and c['bisections']==0 and not c['halfTies']
intervals=[(tuple(map(F,iv)),m) for iv,m in c['allRootIntervals']];assert len(intervals)==6
last=F(0)
for (a,b),m in intervals:
 assert last<a<b and m==1 and val(poly,a)!=0 and val(poly,b)!=0
 assert variations(a)-variations(b)==1;last=b
lo,hi=map(F,c['rootInterval']);assert (lo,hi)==intervals[0][0] and c['rootStart']==c['rootInterval']
assert variations('-inf')==variations(lo) and variations(lo)-variations(hi)==1
def ivmul(a,b):
 z=[x*y for x in a for y in b];return min(z),max(z)
def ivval(p,iv):
 z=(F(0),F(0))
 for a in reversed(p):
  L,H=ivmul(z,iv);z=L+a,H+a
 return z
den=ivval(cofs[0],(lo,hi));assert den[0]>0 or den[1]<0
assert list(map(str,den))==c['denInterval']
rs=[];rounded=[]
def nearest(t):
 u=abs(t);q,r=divmod(u.numerator,u.denominator);return (q+(2*r>=u.denominator))*(-1 if t<0 else 1)
for p2 in cofs[1:]:
 a=ivval(p2,(lo,hi));v=[x/y for x in a for y in den];r=min(v),max(v)
 assert nearest(r[0])==nearest(r[1]);k=nearest(r[0]);assert -16384<=k<=16384
 rs.append(list(map(str,r)));rounded.append(k)
assert rs==c['ratioIntervals'] and c['coeff']==[1]+rounded
# Verify cofactor residual polynomial identity: (R−λG)adj(A)e0 = det(A)e0.
for i in range(6):
 p2=[]
 for j in range(6):p2=add(p2,mul([F(R[i][j]),F(-G[i][j])],cofs[j]))
 assert p2==([F(x) for x in poly] if i==0 else [])
print('exact Bareiss interpolation determinant/cofactors, all six simple roots and coefficient intervals PASS',c['coeff'],flush=True)
# Frozen sole coefficients, no new candidate solve. Full metric contractions.
ref=F(P,4*Q)
def calc(a):
 def q(Z):return sum(a[i]*Z[i][j]*a[j] for i in range(6) for j in range(6))
 N,M,Sa,Ra=map(q,(G,T,S,R));E=F(M,4*N);V=F(N*Sa-M*M,16*N*N);obj=F(Ra,Q*Q*N)
 assert N>0 and V>=0 and obj==16*(V+(E-ref)**2)
 U=-((-E.numerator*10**12)//E.denominator);L=E.numerator*10**12//E.denominator
 return dict(coeff=a,N=str(N),M=str(M),S=str(Sa),R=str(Ra),E=str(E),V=str(V),objective=str(obj),E_display=float(E),V_display=float(V),objective_display=float(obj),upperTicks=U,floorTicks=L)
ro=calc(old['coeff']);rp=calc(sparent['coeff']);rc=calc(c['coeff'])
for k in ('N','M','S','E','V','upperTicks'):assert ro[k]==old[k] and rp[k]==sparent[k]
E,V=F(rc['E']),F(rc['V']);oe,ov=F(ro['E']),F(ro['V']);pe,pv=F(rp['E']),F(rp['V'])
eg=E<=oe and rc['upperTicks']<=ro['upperTicks'];vg=V<=3*pv/4
gain=oe-E;prior=oe-pe;dg=ro['upperTicks']-rc['upperTicks'];pdg=ro['upperTicks']-rp['upperTicks']
sv=V<=ov;se=gain>=prior/2 and dg>=(pdg+1)//2
out=dict(status='pass' if eg and vg else 'material-nonwin',candidate=rc,old=ro,reference=rp,energyGate=eg,varianceGate=vg,primary=eg and vg,stretchVariance=sv,stretchEnergy=se,stretch=eg and vg and sv and se,exactGainVsOld=str(gain),directedGainVsOldTicks=dg,varianceReductionVsReference=str(1-V/pv),strictBestUpper=rc['upperTicks']<rp['upperTicks'],lower='-23.396809')
Path('independent-result.json').write_text(json.dumps(out,indent=2)+'\n')
Path('independent-gram.json').write_text(json.dumps(dict(G=p['G'],T=p['T'],S=p['S'],R=[[str(x) for x in row] for row in R],P=str(P),Q=str(Q),proof=minors),indent=2)+'\n')
Path('root-proof.json').write_text(json.dumps(dict(polynomial=list(map(str,reversed(poly))),cofactors=[list(map(str,reversed(x))) for x in cofs],sturm=[list(map(str,s)) for s in seq],allRootIntervals=c['allRootIntervals'],rootInterval=c['rootInterval'],denInterval=list(map(str,den)),ratioIntervals=rs,coeff=c['coeff']),indent=2)+'\n')
print('exact physical',float(E),float(V),'energyGate',eg,'varianceGate',vg,'stretchVariance',sv,'stretchEnergy',se,flush=True)
