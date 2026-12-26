# actual 4x4 P spinless tV rank5 exact momentum blocks and rational Gram certifications
import sys,json,math
from fractions import Fraction as F
from itertools import product,combinations
from collections import defaultdict,Counter
from math import isqrt,comb
import numpy as np
L=4;N=16;NF=5;ks=list(product(range(L),repeat=2));ix={k:i for i,k in enumerate(ks)};c=[2,0,-2,0]
ep=[-c[x]-c[y]for x,y in ks];occ=[i for i,x in enumerate(ep)if x<0];s0=sum(1<<i for i in occ)
assert len(occ)==NF and sum(ep[i]for i in occ)==-12 and tuple(sum(ks[i][a]for i in occ)%L for a in (0,1))==(0,0)
def act(s,i,cre):
 if bool(s>>i&1)==cre:return None
 return s^(1<<i),(-1)**((s&((1<<i)-1)).bit_count())
def Wcolumn(s):
 out=defaultdict(int);o=[i for i in range(N)if s>>i&1]
 for i,j in combinations(o,2):
  u,z=act(s,i,False);u,a=act(u,j,False);z*=a
  for h,k in ks:
   i0,j0=ks[i],ks[j];a=ix[((i0[0]+h)%L,(i0[1]+k)%L)];b=ix[((j0[0]-h)%L,(j0[1]-k)%L)]
   y=act(u,b,True)
   if y is None:continue
   v,t=y;y=act(v,a,True)
   if y is None:continue
   v,r=y;out[v]+=z*t*r*(c[h]+c[k])
 return out
B={k:[]for k in ks}
for p in combinations(range(N),NF):
 k=tuple(sum(ks[i][a]for i in p)%L for a in (0,1));B[k].append(sum(1<<i for i in p))
assert sum(map(len,B.values()))==comb(N,NF)==4368
assert all(len(x)==273 for x in B.values())
data={}
for k,st in B.items():
 idx={s:i for i,s in enumerate(st)};K=np.array([sum(ep[i]for i in range(N)if s>>i&1)for s in st],dtype=np.int64);W=np.zeros((len(st),len(st)),dtype=np.int64)
 for j,s in enumerate(st):
  for y,v in Wcolumn(s).items():
   if v:assert y in idx;W[idx[y],j]=v
 assert np.array_equal(W,W.T);data[k]=(st,idx,K,W)
assert min(data[(0,0)][2])==-12 and sorted(data[(0,0)][2])[1]==-8
assert min(min(x[2])for k,x in data.items()if k!=(0,0))==-10
# exact residual histogram, literal CAR vs antisymmetrized amplitudes
col=Wcolumn(s0);hist=Counter()
for s,z in col.items():
 if s!=s0 and z:hist[sum(ep[i]for i in range(N)if s>>i&1)+12]+=z*z
assert col[s0]==32 and hist=={4:192,8:144,12:16} and sum(hist.values())==352
D=F(col[s0],N);variance=F(sum(hist.values()),N*N)
un=[i for i in range(N)if i not in occ]
def w(a,i):return c[(ks[a][0]-ks[i][0])%L]+c[(ks[a][1]-ks[i][1])%L]
def tot(a,b):return tuple((x+y)%L for x,y in zip(ks[a],ks[b]))
alt=Counter()
for i,j in combinations(occ,2):
 for a,b in combinations(un,2):
  if tot(a,b)==tot(i,j):
   z=w(a,i)-w(b,i)
   if z:alt[ep[a]+ep[b]-ep[i]-ep[j]]+=z*z
assert hist==alt and sum(4-w(i,j)for i,j in combinations(occ,2))==col[s0]
# positivity via rounded Cholesky and exact integer residual. Proposal arithmetic not trusted.
Qscale=1<<44;radix=1<<24
def cert(Hnum,Hden,target,epsilon,vec=None,tau=F(0)):
 n=Hnum.shape[0];norm=sum(x*x for x in vec)if vec is not None else 1
 if vec is not None:assert norm>0 and tau>0
 den=math.lcm(Hden,target.denominator,(tau/norm).denominator)
 hn=den//Hden;shift=int(target*den);t=int(tau*den/norm)
 A=Hnum.astype(float)/Hden-float(target)*np.eye(n)
 if vec is not None:
  vf=np.array(vec,dtype=float);A+=float(tau)*np.outer(vf,vf)/norm
 R=np.linalg.cholesky(A-float(epsilon)*np.eye(n))
 Ri=np.rint(R*Qscale).astype(np.int64)
 hi=Ri//radix;lo=Ri-hi*radix
 maxh=int(np.max(np.abs(hi)));maxl=int(np.max(np.abs(lo)))
 assert n*maxh*maxh<2**62 and n*maxl*maxl<2**62 and n*maxh*maxl<2**62
 hh=hi@hi.T;ll=lo@lo.T;hl=hi@lo.T
 # exact integer combination; do NOT sum int64 products beyond guard
 margins=[]
 for i in range(n):
  d=0;off=0
  for j in range(n):
   v=int(Hnum[i,j])*hn-(shift if i==j else 0)
   if vec is not None:v+=t*vec[i]*vec[j]
   gram=int(hh[i,j])*radix*radix+(int(hl[i,j])+int(hl[j,i]))*radix+int(ll[i,j])
   r=v*Qscale**2-gram*den
   if i==j:d=r
   else:off+=abs(r)
  assert d>off,(target,i,d,off)
  margins.append(d-off)
 return str(F(min(margins),den*Qscale**2))
def flo(x):return F((x*10**12).__floor__(),10**12)
def cei(x):return F((x*10**12).__ceil__(),10**12)
def sqrtup(x):return F(isqrt(x.numerator*10**40//x.denominator)+1,10**20)
Utargets=[(F('.01'),F('-11.98002630'),F('-9.983')),(F('.1'),F('-11.80261112'),F('-9.828')),(F(1),F('-10.24065051'),F('-8.465')),(F(10),F('-4.05205529'),F('-3.481'))]
old={F('.01'):F(-172513,230400),F('.1'):F(-17003,23040),F(1):F(-3687,5200),F(10):F(-36773,57600)}
witness=json.load(open(sys.argv[1])) if len(sys.argv)>1 else None
out=[]
for V,Lb,Lgap in Utargets:
 st,idx,K,W=data[(0,0)];Hden=N*V.denominator;Hnum=np.diag(K*Hden)+V.numerator*W
 if witness is None:
  E,Q=np.linalg.eigh(Hnum.astype(float)/Hden)
  q=list(map(int,np.rint(Q[:,0]*10**9).astype(np.int64)))
 else:q=next(x['q']for x in witness if F(x['V'])==V)
 assert len(q)==len(st) and all(isinstance(x,int)for x in q)
 norm=sum(x*x for x in q);assert norm>0
 kr=sum(int(k)*x*x for k,x in zip(K,q));wr=sum(x*y*int(W[i,j])for i,x in enumerate(q)for j,y in enumerate(q)if W[i,j])
 U=F(kr,norm)+V*F(wr,N*norm)
 assert Lb<=U<Lgap
 # all other momentum blocks H>=Lgap, momentum zero H>=Lb and <=one eigen below Lgap.
 groundmargin=cert(Hnum,Hden,Lb,F(1,10**9))
 g0=cert(Hnum,Hden,Lgap,F(1,100000),q,F(16))
 margins={'0,0':g0}
 for k,(bst,bidx,bK,bW)in data.items():
  if k==(0,0):continue
  HH=np.diag(bK*Hden)+V.numerator*bW
  margins[f'{k[0]},{k[1]}']=cert(HH,Hden,Lgap,F(1,100000))
 assert Lb/N>old[V]
 # exact ground trial overlap and observable bounds from full gap and energy residual
 missing=(U-Lb)/(Lgap-Lb);assert 0<=missing<1
 trace=sqrtup(missing)
 free=F(q[idx[s0]]**2,norm)
 free_lo=max(F(0),free-trace);free_hi=min(F(1),free+trace)
 # I toggles k,k+Q, on a single spinless orbital. I^2 via norm Iq, no basis truncation.
 outv=defaultdict(int)
 for s,x in zip(st,q):
  for i in range(N):
   a,b=ks[i];j=ix[((a+2)%L,(b+2)%L)]
   z=act(s,i,False)
   if z is None:continue
   u,sg=z;z=act(u,j,True)
   if z:outv[z[0]]+=x*sg*z[1]
 m2=F(4*sum(x*x for x in outv.values()),N*N*norm);mmax=F(4*NF*NF,N*N)
 mlo=max(F(0),m2-mmax*trace);mhi=min(mmax,m2+mmax*trace)
 C=F(wr,N*N*norm);Cmax=F(2*NF,N)
 clo=max(F(0),C-Cmax*trace);chi=min(Cmax,C+Cmax*trace)
 # Compare independent Feshbach if trial self isolated under H>=K.
 ff=None
 if U<-10:
  S=sum(F(n,N*N)/(F(-12+d)-U)for d,n in hist.items())
  ef=-12+V*D-V*V*S
  fid=1/(1+V*V*S/(-8-U))
  ff=dict(lower=str(ef/N),fidelity=str(fid),global_gap=str(-10-U),momentum_gap=str(-8-U))
 row=dict(V=str(V),L=str(Lb/N),U=str(U/N),Ltotal=str(Lb),Utotal=str(U),oldL=str(old[V]),E1lower=str(Lgap),global_gap_floor12=str(flo(Lgap-U)),norm=str(norm),q=q,groundmargin=groundmargin,gapmargins=margins,trial_fidelity_floor12=str(flo(1-missing)),free_trial=str(free),free_fidelity_interval=[str(flo(free_lo)),str(cei(free_hi))],M2trial=str(m2),M2interval=[str(flo(mlo)),str(cei(mhi))],Ctrial=str(C),Cinterval=[str(flo(clo)),str(cei(chi))],Feshbach=ff)
 out.append(row);print('V',V,'L/U',float(Lb/N),float(U/N),'gap',float(Lgap-U),'free',float(free_lo),float(free_hi),'M2',float(mlo),float(mhi),'margin',float(F(groundmargin)),flush=True)
if witness is not None:
 for a,b in zip(out,witness):
  assert {k:v for k,v in a.items()if k not in ('groundmargin','gapmargins')}=={k:v for k,v in b.items()if k not in ('groundmargin','gapmargins')}
print('ROWS',json.dumps(out,separators=(',',':')))
