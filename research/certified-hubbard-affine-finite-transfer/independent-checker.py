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

from itertools import product
import csv,hashlib
raw=json.load(open(P/'certified.json'));reg={r['instance']:r for r in csv.DictReader(open(P/'finite_registry_subset.csv'))}
def bands(L):
 if L==4:c=list(map(iv,[1,0,-1,0]))
 elif L==6:c=list(map(iv,[1,F(1,2),F(-1,2),-1,F(-1,2),F(1,2)]))
 elif L==8:
  x=div(sqrtb(iv(2)),iv(2));c=[iv(1),x,iv(0),neg(x),iv(-1),neg(x),iv(0),x]
 else:raise ValueError(L)
 eps=[mul(iv(-2),add(a,b))for a in c for b in c]
 return c,eps
def rangeq(a):return F(a[0],S),F(a[1],S)
def minI(eps,t):
 pairs=[rangeq(sub(e,iv(t)))for e in eps];return tuple(sum((min(0,z[k])for z in pairs),F(0))/len(eps)for k in (0,1))
def linear(a,e,b):return add(mul(iv(a),e),iv(b))
for r in raw:
 L,Nf=int(r['L']),int(r['Nf']);V=L*L;n,U,mu,pa,pb,g,ta,tb=map(F,[r[k]for k in ('n','U','mu','pa','pb','gamma','tau_a','tau_b')]);assert n==F(2*Nf,V)
 src=json.load(open(P/(r['id'].split('/')[1]+'.json')));assert src['boundary']=='P'and src['n_sites']==V and src['params']=={'Nf':Nf,'U':int(U)}
 # exact periodic adjacency count independent of symbol charpoly; Fourier eigenfunctions factor analytically on nearest periodic graph.
 sites=list(product(range(L),repeat=2));E=set()
 for x,y in sites:
  for a,b in [((x+1)%L,y),(x,(y+1)%L)]:
   edge=tuple(sorted(((x,y),(a,b))));assert edge not in E;E.add(edge)
 assert len(E)==2*V and all(sum(v in e for e in E)==4 for v in sites)
 assert [(a,b)for a in range(1,L+1)for b in range(a+1)if a*a+b*b==V]==[(L,0)]
 c,eps=bands(L);inside=[]
 for e in eps:
  lo,hi=rangeq(e);assert hi<mu or lo>mu;inside.append(hi<mu)
 p=F(sum(inside),V);assert p==F(r['p'])==F(r['p_center'])
 qx=(0,0);qy=(0,0)
 for i,b in enumerate(inside):
  if b:qx=add(qx,c[i//L]);qy=add(qy,c[i%L])
 qx=div(qx,iv(V));qy=div(qy,iv(V));ql=max(F(qx[0],S),F(qy[0],S));qh=min(F(qx[1],S),F(qy[1],S));assert F(r['q_lower'])<=ql<=qh<=F(r['q_upper'])
 A=1+ta/4;B=1-tb/4;tm=(mu-pb)/B;tp=(mu+pa)/A;assert A>0 and B>0 and tm<=mu<=tp
 Lsafe,count,piv=local(r,U,0,0,p,p,ql,qh)
 # explicit affine occupation minima for e intervals.
 dl=du=F(0)
 for e,b in zip(eps,inside):
  if b:
   a=rangeq(linear(1,e,-mu));z=rangeq(linear(tb/4,e,-pb));v=(min(a[0],z[0]),min(a[1],z[1]))
  else:
   a=rangeq(linear(A,e,-mu-pa));v=(min(F(0),a[0]),min(F(0),a[1]))
  dl+=v[0]/V;du+=v[1]/V
 I0=minI(eps,mu);Im=minI(eps,tm);Ip=minI(eps,tp);h=1-A-B;d=A*(tp-mu)-B*(mu-tm)
 sl=h*I0[0 if h>=0 else 1]+B*Im[0]+A*Ip[0]+d*p;su=h*I0[1 if h>=0 else 0]+B*Im[1]+A*Ip[1]+d*p
 assert max(dl,sl)<=min(du,su);lower=(mu-g)*n+2*max(dl,sl)+Lsafe
 assert lower>=F(r['lower'])>F(r['old'])==F(reg[r['id']]['physical_lower_exact'])
 assert F(r['total_lower'])==V*F(r['lower'])
 print('INDEPENDENT FINITE EXACT PASS',r['id'],'p',p,'q interval',float(ql),float(qh),'lower',r['lower'],'reserve',float(lower-F(r['lower'])),'PSD',count,'total',r['total_lower'],flush=True)
