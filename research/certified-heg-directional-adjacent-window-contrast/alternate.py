from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
import json
PI=F('3.141592653589793238462643383279');PU=PI+F(1,10**30)
def atan(x,n):
 a=sum((-1)**j*x**(2*j+1)/(2*j+1)for j in range(n));b=a+(-1)**n*x**(2*n+1)/(2*n+1);return min(a,b),max(a,b)
a,b=atan(F(1,2),60);c,e=atan(F(1,3),60);assert PI<4*(a+c)<=4*(b+e)<PU
def up(x,scale=10**12): return F(-((-x.numerator*scale)//x.denominator),scale)
def sqrtlo(x,S=10**12):return F(isqrt(x.numerator*S*S//x.denominator),S)
def sqrtup(x,S=10**12):return sqrtlo(x,S)+F(1,S)
def cube_hi(x,S=10**12):
 n=x.numerator*S**3//x.denominator;l,h=0,1
 while h**3<=n:h*=2
 while h-l>1:
  m=(l+h)//2
  if m**3<=n:l=m
  else:h=m
 return F(h,S)
def exp_hi(x):
 assert x>=0
 s=0
 while x>1:x/=2;s+=1
 term=F(1);a=term
 for j in range(1,25):term*=x/j;a+=term
 a=up(a+term*x/25/(1-x/26),10**30)
 for _ in range(s):a=up(a*a,10**30)
 return a
def sin2(a,j):
 assert a in (F(1,2),F(1,3),F(1))
 if a==1:return F(0)
 if a==F(1,2):return F(j%2)
 return F(0) if j%3==0 else F(3,4)
def coeff(a,b,j,l,pi):
 # g_a: +1 on [0,a), -1 on [a,2a); window h_b: 1 on [0,b).
 u=4*sin2(a,j);v=4*sin2(b,l)
 return u*u/(4*pi*pi*j*j)*(b*b if l==0 else v/(4*pi*pi*l*l))
def q2(lat,N,j,l):
 if lat=='square':return 4*PU/N*(j*j+l*l)
 if lat=='triangular':return 8*PU/(sqrtlo(F(3))*N)*(j*j+l*l-j*l)
 M={'sc':1,'bcc':2,'fcc':4}[lat]
 unit=cube_hi(36*PU**4/(N*M)**2)
 B={'sc':[(1,0,0),(0,1,0)],'bcc':[(1,1,0),(1,0,1)],'fcc':[(1,1,1),(1,-1,-1)]}[lat]
 k=tuple(j*x+l*y for x,y in zip(*B))
 cosets={'sc':[(0,0,0)],'bcc':[(0,0,0),(1,1,1)],'fcc':[(0,0,0),(1,1,0),(1,0,1),(0,1,1)]}[lat]
 assert sum((-1)**sum(a*b for a,b in zip(k,s)) for s in cosets)==len(cosets)
 return unit*sum(x*x for x in k)
def CW(d,lat,N,j,l,sig):
 Q=q2(lat,N,j,l)
 if d==2:
  q=sqrtup(Q); assert q<=F(19,10)
  C=F('1.106103066708001')
  W=max(F('.17753'),2/q-C)
  return C,1/W
 if sig==0:
  C=F('.898334428208'); W=3/Q-2*C;assert W>0
  return C,1/W
 C=up(1/(2*sig*sqrtlo(PI,10**15))+3*sig*sig/2)
 return C,Q*exp_hi(sig*sig*Q)/3
@lru_cache(None)
def mode(d,lat,N,a,b,j,l,sig):
 low=coeff(a,b,j,l,PU);high=coeff(a,b,j,l,PI)
 assert low>0 and high>=low
 C,inv=CW(d,lat,N,j,l,sig)
 return low,2*high*inv,C
def prior_cap(id,lat,N,K,prior):
 # A or B must have at least K labels if |D|>=K. In 2D only, inscribe
 # each one-third patch in a reference ball with conservative circumscribed radius.
 vals=[]
 if lat not in ('square','triangular'):return F(1),[]
 radius2=(PU*N/18 if lat=='square' else PU*N/(6*sqrtlo(F(3))))
 for row in prior:
  if row[0]!=id:continue
  R,M=F(row[1]),F(row[2])
  if R*R>=radius2 and M*R*R<=K:
   vals.append((min(F(1),2*F(row[4])),R,M))
 if vals:
  z=min(vals);return z[0],[str(z[1]),str(z[2])]
 return F(1),[]
from pathlib import Path
D=json.loads(Path('proposals.json').read_text());prior=json.loads(Path('prior_finite2_wins.json').read_text())
rows=[]
for r in D['prop']:
 id,d,N,lat,c,a,b,sig=[r[k]for k in ('id','d','N','lat','c','a','b','sig')]
 c,a,b,sig=map(F,(c,a,b,sig));base=2*a*b
 assert len(set(map(tuple,r['modes'])))==len(r['modes'])
 mm=[mode(d,lat,N,a,b,j,l,sig) for j,l in r['modes'] if j>0]
 assert len(mm)==len(r['modes']) and mm
 tail=base-2*sum(x[0] for x in mm);assert tail>=0
 gamma=max(x[1] for x in mm);Cost=mm[0][2];assert all(x[2]==Cost for x in mm)
 delta=Cost-c;assert delta>=0
 v=up(tail+gamma*delta)
 assert v<base
 caps=[]
 for threshold in (F(1,4),F(1,2),2*a*b):
  K=-((-threshold*N)//1)
  t=F(K,N)
  mark=min(F(1),base/t)
  prev,source=(prior_cap(id,lat,N,K,prior) if r['kind']=='local-third-patch' and d==2 else (F(1),[]))
  baseline=min(mark,prev)
  ans=min(baseline,up(v/(t*t)))
  caps.append(dict(K=int(K),threshold=str(threshold),bound=str(ans),markov=str(mark),prior_ball=str(prev),prior_ball_source=source,strict=ans<baseline))
 rows.append(dict(id=id,kind=r['kind'],a=str(a),b=str(b),modes=len(mm),sigma=str(sig),tail=str(up(tail)),gamma=str(up(gamma)),C=str(Cost),variance=str(v),trivial=str(base),caps=caps))
import hashlib
assert hashlib.sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest()=='31a283aff0d6f853b8fa21309cc6fd091fb1dc4b87498f9cecdd6dbd64427ac2'
assert rows==json.loads(Path('rows1.json').read_text())+json.loads(Path('rows2.json').read_text())
print('all174 exact second moments and358 strict tail endpoints PASS','31a283aff0d6f853b8fa21309cc6fd091fb1dc4b87498f9cecdd6dbd64427ac2')
