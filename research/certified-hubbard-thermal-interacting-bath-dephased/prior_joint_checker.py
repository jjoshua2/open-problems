import json,sys
from fractions import Fraction as F
from pathlib import Path
from math import floor,ceil
sys.path.insert(0,'qmbl_hubbard_gt_patch')
from intervals import I,PI,cos,exp,log,expand
R={}
for p in ['qmbl_hubbard_gt_patch/combined.json','qmbl_hubbard_gt_doped/combined.json']:
 for x in json.load(open(p)):
  R[(F(x.get('n',1)),x['U'],F(x['T']))]=(F(x['old_combined']),F(x['new_combined']),F(x['upper']))
g={(F(1),2):(F('-1.354463625'),F('-1.1483222')),(F(1),4):(F('-1.08778831'),F('-.8086979')),(F(1),8):(F('-.68915834'),F('-.48756')),(F(1),12):(F('-.49138667'),F('-.34140')),(F('.3'),4):(F('-.934011917'),F('-.86609')),(F('.6'),8):(F('-1.250316562360665'),F('-.92522784')),(F('.875'),6):(F('-1.077623566'),F('-.7441456635'))}
g.update({(F(1),6):(F('-.85394084'),F('-.61343')),(F('.3'),8):(F('-.93372841'),F('-.81877')),(F('.6'),4):(F('-1.3431802722113284'),F('-1.13134')),(F('.875'),2):(F('-1.426714758439404'),F('-1.24442')),(F('.875'),4):(F('-1.254339563'),F('-.94206879')),(F('.875'),8):(F('-.95859209'),F('-.580227')),(F('.875'),12):(F('-.82801446'),F('-.537201893'))})
kf={F(1):F('-1.62113894'),F('.3'):F('-.93884351'),F('.6'):F('-1.437416399'),F('.875'):F('-1.607771556')}
mus={F('.3'):['-2.8239','-4.1137','-7.2805','-14.0508'],F('.6'):['-1.4311','-2.0558','-3.5837','-6.8777'],F('.875'):['-.4276','-.6145','-1.0659','-2.0415'],F(1):['0']*4}
# Input verified exact reference table through command argument (existing archived blob).
refs=json.loads(sys.argv[1])
# exact freePressure lower via positive canonical coefficient <= GC, same strip as archived pressure.
N=48;h=N//2;trig=[cos(PI*F(2*i+1,N))for i in range(h)]
den=(exp(F(N,2))-1).lower()
def fl(x,scale=10**12):return F(floor(x*scale),scale)
def ce(x,scale=10**12):return F(ceil(x*scale),scale)
free={}
for n,mm in mus.items():
 for T,m in zip([1,2,4,8],mm):
  mu=F(m);P=sum(log(1+exp((2*(x+y)+mu)/T))for x in trig for y in trig)/h**2
  P=expand(P,4*(4+(5+abs(mu))/T)/den)
  free[n,F(T)]=fl(mu*n-2*T*P.upper())
print('FREE',json.dumps({str(n)+':'+str(t):str(v)for(n,t),v in free.items()}),flush=True)
# Plane k>=a+b*d+c*s (lower) / k<=... upper. Cross entropy reference also upper s+eta*d-lambda*k/4<=A.
# Polygon constraints plane A+B*d+C*s >=0. Polygon clip exact, vertices closed.
def clip(P,a,b,c):
 if not P:return []
 out=[]
 for x,y in zip(P,P[1:]+P[:1]):
  z=a+b*x[0]+c*x[1];w=a+b*y[0]+c*y[1]
  if z>=0:out.append(x)
  if (z<0<w)or(w<0<z):
   t=z/(z-w);out.append((x[0]+t*(y[0]-x[0]),x[1]+t*(y[1]-x[1])))
 return list(dict.fromkeys(out))
def intersect(P,L,U):
 for a,b,c in U:
  for x,y,z in L:
   P=clip(P,a-x,b-y,c-z)
   if not P:return []
 return P
def setup(n,u,T,kind):
 p=n/2;d0=p*p;H=ce((-2*(p*log(p)+(1-p)*log(1-p))).upper())
 L=[(kf[n],0,0)]
 U=[(F(0),0,0),(u*d0,-u,0)]
 for (nn,uu),(l,h) in g.items():
  if nn==n:L.append((l,-uu,0))
 # all exact same-density T0 ground floors, including negative-U half PH.
 if n==1:
  for (nn,uu),(l,h) in g.items():
   if nn==n:L.append((l-F(uu,2),uu,0))
 if kind=='baseline': fup=g[n,u][1]
 else:
  fup=R[n,u,T][2]
  for(nn,uu,tt),v in R.items():
   if nn!=n:continue
   l=v[0 if kind=='old' else 1];L.append((l,-uu,tt))
   if n==1:L.append((l-F(uu,2),uu,tt))
  for (nn,tt),v in free.items():
   if nn==n:L.append((v,0,tt))
 U.append((fup,-u,T))
 P=[(F(0),F(0)),(d0,F(0)),(d0,H),(F(0),H)]
 # 64 cross-entropy local occupation tangents, valid law at mean d, no spin-sector mixing.
 for idx in range(1,65):
  d=d0*F(idx,64)
  l0,l1,l2=[-log(x).lower() for x in (1-n+d,n/2-d,d)]
  aa=(1-n)*l0+n*l1; bb=l0-2*l1+l2
  P=clip(P,aa,bb,-1)
 # all 143 previously independently audited entropy lines (selected using upper A and lower eta).
 for a,e,ll,w,z in refs[str(n)]:
  a,e,ll=map(F,(a,e,ll))
  if ll==0:P=clip(P,a,-e,-1)
  else:L.append((-4*a/ll,4*e/ll,4/ll))
 Q=intersect(P,L,U);assert Q,(n,u,T,kind)
 return Q,L,U,H
# exact objective enclosure via rational fixed-grid feasibility; lower and upper k+u*d.
def extrema(P,L,U,u):
 # minimize by feasibility k+u*d<=x; max by >=x.
 # exact lo/hi grid guaranteed contains [-8,12].
 scale=10**6
 def feasible(z,low):
  x=F(z,scale)
  if low:return bool(intersect(P,L,[(x,-u,0)]))
  return bool(intersect(P,[(x,-u,0)],U))
 a,b=-8*scale,12*scale
 assert not feasible(a,True) and feasible(b,True)
 while b-a>1:
  m=(a+b)//2
  if feasible(m,True):b=m
  else:a=m
 lo=F(a,scale)
 a,b=-8*scale,12*scale
 assert feasible(a,False) and not feasible(b,False)
 while b-a>1:
  m=(a+b)//2
  if feasible(m,False):a=m
  else:b=m
 return lo,F(b,scale)
def compute(n,u,T,kind):
 P,L,U,H=setup(n,u,T,kind)
 ds=min(x[0]for x in P),max(x[0]for x in P)
 ss=min(x[1]for x in P),max(x[1]for x in P)
 # joint K/E using exact line and polytope. Outward rational 10^-6.
 k=extrema(P,L,U,0);e=extrema(P,L,U,u)
 return [max(F(0),fl(ds[0],10**6)),min(n*n/4,ce(ds[1],10**6)),max(F(0),fl(ss[0],10**6)),min(H,ce(ss[1],10**6)),max(kf[n],k[0]),min(F(0),k[1]),max(g[n,u][0],e[0]),min(u*n*n/4,e[1])]
res=[]
for (n,u,T)in sorted(R):
 b=compute(n,u,T,'baseline');o=compute(n,u,T,'old');v=compute(n,u,T,'new')
 for x,y,z in zip(b[::2],o[::2],v[::2]):assert x<=y<=z
 for x,y,z in zip(b[1::2],o[1::2],v[1::2]):assert x>=y>=z
 r=dict(n=str(n),U=u,T=str(T),baseline=list(map(str,b)),old=list(map(str,o)),new=list(map(str,v)))
 res.append(r);print('ROW',json.dumps(r),flush=True)
print('FINAL',json.dumps(res))
