from fractions import Fraction as F
from itertools import product,permutations
from functools import lru_cache
from math import isqrt
import json,sys
def atan(x,n=90):
 s=sum((-1)**k*x**(2*k+1)/F(2*k+1)for k in range(n));t=s+(-1)**n*x**(2*n+1)/F(2*n+1);return min(s,t),max(s,t)
a,b=atan(F(1,5));c,d=atan(F(1,239))
S=10**40;pl=F((16*a-4*d)*S//1,S);pu=F(-((-(16*b-4*c)*S)//1),S)
D=10**16
def hi(x):return F(-((-x.numerator*D)//x.denominator),D)
def lo_sqrt(x):return F(isqrt(x.numerator*D*D//x.denominator),D)
def hi_sqrt(x):return lo_sqrt(x)+F(1,D)
def hi_cbrt(x):
 n=x.numerator*D**3//x.denominator;l,u=0,1
 while u**3<=n:u*=2
 while u-l>1:
  m=(l+u)//2
  if m**3<=n:l=m
  else:u=m
 return F(u,D)
def exp_hi(x):
 k=0
 while x>F(1,2):x/=2;k+=1
 z=t=F(1)
 for i in range(1,37):t=t*x/i;z+=t
 z=hi(z+t*x/37/(1-x/38))
 for _ in range(k):z=hi(z*z)
 return z
B={'sc':[(1,0,0),(0,1,0),(0,0,1)],'bcc':[(1,1,0),(1,0,1),(0,1,1)],'fcc':[(1,1,1),(1,-1,-1),(-1,1,-1)]}
CSET={'sc':[(0,0,0)],'bcc':[(0,0,0),(1,1,1)],'fcc':[(0,0,0),(1,1,0),(1,0,1),(0,1,1)]}
for lat,vec in B.items():
 det=sum((-1 if sum(p[i]>p[j]for i in range(3)for j in range(i+1,3))%2 else 1)*__import__('math').prod(vec[i][p[i]]for i in range(3))for p in permutations(range(3)))
 assert abs(det)==len(CSET[lat])
 assert all(sum(x*y for x,y in zip(v,c))%2==0 for v in vec for c in CSET[lat])
# independent Fourier integral factor |1−exp(2πi j a)|².
def absphase(a,j):
 t=a*j%1
 if t==0:return F(0)
 if t==F(1,2):return F(4)
 assert t in [F(1,3),F(2,3)]
 return F(3)
def weight(a,b,j,l,p):
 g=absphase(a,j)**2/(4*p*p*j*j)
 h=b*b if l==0 else absphase(b,l)/(4*p*p*l*l)
 return g*h
@lru_cache(None)
def mode(lat,N,a,b,j,l,sig):
 wl=weight(a,b,j,l,pu);wh=weight(a,b,j,l,pl);assert 0<wl<=wh
 if lat=='square':
  q2=4*pu*(j*j+l*l)/N
 elif lat=='triangular':
  q2=8*pu*(j*j+l*l-j*l)/(N*lo_sqrt(F(3)))
 else:
  k=tuple(j*x+l*y for x,y in zip(*B[lat][:2]));m=len(CSET[lat])
  assert sum(1 if sum(a*b for a,b in zip(k,t))%2==0 else -1 for t in CSET[lat])==m
  q2=hi_cbrt(F(36)*pu**4/(N*m)**2)*sum(x*x for x in k)
 if lat in ['square','triangular']:
  q=hi_sqrt(q2);assert q<=F(19,10)
  C=F('1.106103066708001');w=max(F('.17753'),2/q-C);assert w>0
  inv=1/w
 elif not sig:
  C=F('.898334428208');w=3/q2-2*C;assert w>0;inv=1/w
 else:
  C=1/(2*sig*lo_sqrt(pl))+3*sig*sig/2
  inv=q2*exp_hi(sig*sig*q2)/3
 return wl,2*wh*inv,C
prior=json.loads(sys.argv[3]);P=json.loads(sys.argv[1]);R=json.loads(sys.argv[2])
for p,r in zip(P,R):
 assert p['id']==r['id'] and p['kind']==r['kind']
 lat=p['lat'];N=p['N'];a,b,sig,c=map(F,[p['a'],p['b'],p['sig'],p['c']])
 kset={tuple(q)for q in p['modes']};assert len(kset)==r['modes'] and all(j>0 for j,l in kset) and not(kset&{(-j,-l)for j,l in kset})
 M=[mode(lat,N,a,b,j,l,sig)for j,l in kset]
 t=2*a*b-2*sum(q[0]for q in M);g=max(q[1]for q in M);C=M[0][2];assert t>=0 and C>=c and all(q[2]==C for q in M)
 v=t+g*(C-c)
 assert t<=F(r['tail']) and g<=F(r['gamma']) and C<=F(r['C']) and v<=F(r['variance'])<2*a*b
 for x in r['caps']:
  K=x['K'];eps=F(K,N);th=F(x['threshold']);assert K== -((-th*N)//1)
  mark=min(F(1),2*a*b/eps);assert mark==F(x['markov'])
  # independent window circumscription: side lengths scale by 1/3; actual 2D ball cap data same ID.
  comp=F(1)
  if r['kind']=='local-third-patch' and lat in ['square','triangular']:
   r2=pu*N/18 if lat=='square' else pu*N/(6*lo_sqrt(F(3)))
   comp=min([F(1)]+[2*F(y[4])for y in prior if y[0]==p['id'] and F(y[1])**2>=r2 and F(y[2])*F(y[1])**2<=K])
  assert comp==F(x['prior_ball'])
  assert min(mark,comp,v/(eps*eps))<=F(x['bound'])
  assert x['strict']==(F(x['bound'])<min(mark,comp))
 print(p['id'],p['kind'],'PASS',flush=True)
