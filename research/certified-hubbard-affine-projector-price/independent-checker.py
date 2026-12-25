from fractions import Fraction as F
from math import floor,ceil,isqrt,lcm
from bisect import bisect_left,bisect_right
from functools import lru_cache
from pathlib import Path
import json,sys
P=Path(sys.argv[1]);S=10**28;M=262144
def iv(x):
 z=F(x)*S;return floor(z),ceil(z)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 z=[x*y for x in a for y in b];return min(z)//S,-(-max(z)//S)
def div(a,b):
 assert b[0]>0;z=[F(x*S,y)for x in a for y in b];return floor(min(z)),ceil(max(z))
def sqrtb(a):
 x=isqrt(a[0]*S);y=isqrt(a[1]*S);return x,y+(y*y<a[1]*S)
def at(q,N):
 a=sum(F((-1)**j,(2*j+1)*q**(2*j+1))for j in range(N));b=a+F((-1)**N,(2*N+1)*q**(2*N+1));return floor(min(a,b)*S),ceil(max(a,b)*S)
PI=sub(mul(iv(16),at(5,50)),mul(iv(4),at(239,24)))
def trig(x,s):
 term=x if s else iv(1);v=term;xx=mul(x,x)
 for j in range(1,30):
  term=neg(div(mul(term,xx),iv((2*j)*(2*j+1)if s else (2*j)*(2*j-1))));v=add(v,term)
 nxt=neg(div(mul(term,xx),iv(60*61 if s else 59*60)));err=max(abs(a)for a in nxt);return v[0]-err,v[1]+err
h=div(PI,iv(M));C=[iv(1)];Sine=[iv(0)];c=trig(h,False);s=trig(h,True)
for j in range(M):
 C.append(sub(mul(C[j],c),mul(Sine[j],s)));Sine.append(add(mul(Sine[j],c),mul(C[j],s)))
lo=[max(-2*S,-2*x[1])for x in C];hi=[min(2*S,-2*x[0])for x in C]
for j in range(1,M+1):lo[j]=max(lo[j],lo[j-1])
for j in range(M-1,-1,-1):hi[j]=min(hi[j],hi[j+1])
assert all(a<=b for a,b in zip(lo,hi))
# independent exact mean via sin endpoint difference, not midpoint sinc.
means=[mul(iv(-2),div(sub(Sine[j+1],Sine[j]),h))for j in range(M)]
PSL=[0];PSH=[0];cl=[0]
for j,(a,b)in enumerate(means):PSL.append(PSL[-1]+a);PSH.append(PSH[-1]+b);cl.append(cl[-1]+lo[j])
@lru_cache(None)
def band(mu):
 zl,zh=iv(mu);full=poss=lower=upper=0
 for i in range(M):
  a=max(0,min(M,bisect_left(hi,zl-hi[i+1])-1));b=min(M,bisect_left(lo,zh-lo[i]));assert 0<=a<=b<=M
  full+=a;poss+=b;lower+=a*(means[i][0]-zh)+PSL[a];upper+=a*(means[i][1]-zl)+PSH[a]
  # all potentially occupied lower corners in j[a,b) are strictly below upper cutoff.
  lower+=(b-a)*(lo[i]-zh)+cl[b]-cl[a]
 return F(full,M*M),F(poss,M*M),F(lower,M*M*S),F(upper,M*M*S)
print('independent endpoint-sine grid',M,'max enclosure width',float(F(max(b-a for a,b in zip(lo,hi)),S)),flush=True)

# Independent alternate spin-local Fock ordering B-,A+,B+,A-.  Exact c application and density Gram.
order=('Bm','Ap','Bp','Am');Apos=[order.index('Ap'),order.index('Am')];Bpos=[order.index('Bp'),order.index('Bm')]
def act(bits,k,create):
 if bool((bits>>k)&1)==create:return None
 return bits^(1<<k),(-1 if (bits&((1<<k)-1)).bit_count()&1 else 1)
def density(cs,side):
 # c_x and c_y differ signs of antisymmetric coefficients.
 coef=dict(zip(('Ap','Am','Bp','Bm'),cs));C=[[F(0)]*16 for _ in range(16)]
 for i in range(16):
  for k,name in enumerate(order):
   res=act(i,k,name[0]=='B')
   if res:
    j,sg=res;C[j][i]+=sg*coef[name]*(side if name.endswith('m')else 1)
 N=[[sum(C[k][i]*C[k][j]for k in range(16))for j in range(16)]for i in range(16)]
 return N
def ldl(A):
 # direct rational Schur complement (not source integer Bareiss), pivot largest diagonal.
 a=[r[:]for r in A];mins=[]
 while a:
  i=max(range(len(a)),key=lambda i:a[i][i]);a[i],a[0]=a[0],a[i]
  for row in a:row[i],row[0]=row[0],row[i]
  p=a[0][0];assert p>0;mins.append(p)
  a=[[a[j][k]-a[j][0]*a[0][k]/p for k in range(1,len(a))]for j in range(1,len(a))]
 return min(mins)
def local(row,U,p,q,pl,ph,ql,qh):
 pc,qc=F(row['p_center']),F(row['q_center']);cs=list(map(F,row['co_centers']));pa,pb,g,L,ta,tb=map(F,[row['pa'],row['pb'],row['gamma'],row['L_center'],row['tau_a'],row['tau_b']])
 X=density(cs,1);Y=density(cs,-1)
 charges=[sum((i>>k)&1 for k in Apos)-sum((i>>k)&1 for k in Bpos)for i in range(16)]
 groups=[[i for i,g0 in enumerate(charges)if g0==j]for j in range(-2,3)];assert list(map(len,groups))==[1,4,6,4,1]
 for i in range(16):
  for j in range(16):
   if charges[i]!=charges[j]:assert X[i][j]==Y[i][j]==0
 # exact penalties in alternate mode order.
 penalty=[]
 for i in range(16):
  A=(pa+ta)*(1-pc-qc)*((i>>Apos[0])&1)+(pa-ta)*(1-pc+qc)*((i>>Apos[1])&1)
  B=(pb+tb)*(pc+qc)*((i>>Bpos[0])&1)+(pb-tb)*(pc-qc)*((i>>Bpos[1])&1);penalty.append(A+B)
 H=[[g*(X[i][j]+Y[i][j])+(penalty[i]if i==j else F(0))for j in range(16)]for i in range(16)]
 count=0;minp=None
 for A in groups:
  for B in groups: # all 25 charge blocks explicitly, not relying on spin exchange to reduce to 15
   ts=[(i,j)for i in A for j in B];W=[]
   for i,j in ts:
    w=[]
    for k,l in ts:
     z=U*(X[i][k]*X[j][l]+Y[i][k]*Y[j][l])
     if j==l:z+=H[i][k]
     if i==k:z+=H[j][l]
     w.append(z/2-(L if (i,j)==(k,l)else 0))
    W.append(w)
   v=ldl(W);minp=v if minp is None else min(minp,v);count+=1
 assert count==25
 dp=max(abs(pl-pc),abs(ph-pc));dq=max(abs(ql-qc),abs(qh-qc))
 # Independent exact directed coefficient sqrt ranges using interval endpoints.
 ranges=[((1-ph-qh)/2,(1-pl-ql)/2),((1-ph+ql)/2,(1-pl+qh)/2),((pl+ql)/2,(ph+qh)/2),((pl-qh)/2,(ph-ql)/2)]
 es=[]
 for c,(a,b)in zip(cs,ranges):
  assert 0<a<=b;l=sqrtb(iv(a))[0];h=sqrtb(iv(b))[1];es.append(max(abs(c-F(l,S)),abs(F(h,S)-c)))
 dc=F(sqrtb(iv(sum(v*v for v in es)))[1],S);dn=(2+dc)*dc
 perturb=U*(1+(1+dc)**2)*dn+2*abs(g)*dn+2*(abs(pa)+abs(pb)+abs(ta)+abs(tb))*(dp+dq)
 return L-perturb,count,minp
for r in json.load(open(P/'certified.json')):
 n,U,mu,pa,pb,g,ta,tb=map(F,[r[k]for k in ('n','U','mu','pa','pb','gamma','tau_a','tau_b')]);A=1+ta/4;B=1-tb/4;assert A>0 and B>0;tm=(mu-pb)/B;tp=(mu+pa)/A;assert tm<=mu<=tp and [A,B,tm,tp]==[F(r[k])for k in ('slope_a','slope_b','mu_minus','mu_plus')]
 pl,ph,Il,Ih=band(mu);assert pl>=F(r['p_lower'])and ph<=F(r['p_upper'])
 x,y=min(mu*pl,mu*ph),max(mu*pl,mu*ph);ql=-(Ih+y)/4;qh=-(Il+x)/4;assert ql>=F(r['q_lower'])and qh<=F(r['q_upper'])
 Lsafe,count,piv=local(r,U,0,0,pl,ph,ql,qh)
 J=band(tm)[2];K=band(tp)[2];h=1-A-B;d=A*(tp-mu)-B*(mu-tm);E=(mu-g)*n+2*(h*(Il if h>=0 else Ih)+B*J+A*K+d*(pl if d>=0 else ph))+Lsafe
 assert E>=F(r['lower'])>F(r['old'])
 print('INDEPENDENT AFFINE PROJECTOR PASS',n,U,r['lower'],'reserve',float(E-F(r['lower'])),'PSD blocks',count,'min pivot positive',float(piv),flush=True)
