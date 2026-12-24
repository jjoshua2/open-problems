import os
os.environ["OPENBLAS_NUM_THREADS"]="2"
os.environ["OMP_NUM_THREADS"]="2"
from itertools import product
from collections import Counter
from math import isqrt
import itertools as it
"""Independent outward interval evaluation for rational witness.
All transcendental exp(-x) values enclosed by explicit Taylor series; no libm exp.
Basic IEEE arithmetic directed via nextafter, positive dot products use gamma bound.
"""
import numpy as np, gzip,json,sys, math
from fractions import Fraction as Q
np.seterr(all="ignore")
U=2.0**-52  # conservative per-operation bound, twice round-to-nearest u
DN=lambda x:np.nextafter(x,-np.inf)
UP=lambda x:np.nextafter(x,np.inf)
class V:
    def __init__(self,l,h=None):
        self.l=np.asarray(l,dtype=np.float64);self.h=np.asarray(l if h is None else h,dtype=np.float64)
    def __add__(self,b):
        b=cast(b); return V(DN(self.l+b.l),UP(self.h+b.h))
    __radd__=__add__
    def __neg__(self):return V(-self.h,-self.l)
    def __sub__(self,b):return self+(-cast(b))
    def __rsub__(self,b):return cast(b)+(-self)
    def __mul__(self,b):
        b=cast(b);a=self
        if np.all(a.l>=0) and np.all(b.l>=0):return V(DN(a.l*b.l),UP(a.h*b.h))
        v=(a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h)
        return V(DN(np.minimum(np.minimum(v[0],v[1]),np.minimum(v[2],v[3]))),UP(np.maximum(np.maximum(v[0],v[1]),np.maximum(v[2],v[3]))))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=cast(b);assert np.all(b.l>0)
        return self*V(DN(1/b.h),UP(1/b.l))
    def __rtruediv__(self,b):return cast(b)/self
    def __getitem__(self,k):return V(self.l[k],self.h[k])
    @property
    def T(self):return V(self.l.T,self.h.T)
    def clip0(self):return V(np.maximum(self.l,0),np.maximum(self.h,0))
    def abs(self):return V(np.maximum(0,np.maximum(self.l,-self.h)),np.maximum(abs(self.l),abs(self.h)))
    def sum(self,axis=None):
        n=self.l.size if axis is None else self.l.shape[axis]
        g=gamma(n+4)
        # accumulation error on each endpoint bounded by gamma sum abs terms.
        lo=np.sum(self.l,axis=axis);hi=np.sum(self.h,axis=axis)
        al=UP(np.sum(abs(self.l),axis=axis)/DN(1-g));ah=UP(np.sum(abs(self.h),axis=axis)/DN(1-g))
        return V(DN(DN(lo-UP(g*al))-2.0**-900),UP(UP(hi+UP(g*ah))+2.0**-900))
    def max_upper(self):return float(np.max(self.h))
def gamma(n):return UP(n*U/(1-n*U))
def cast(x):
    if isinstance(x,V):return x
    if isinstance(x,(str,Q)):
        q=Q(x);v=float(q)
        return V(v if Q.from_float(v)<=q else DN(v),v if Q.from_float(v)>=q else UP(v))
    return V(x)
def sqrt(x):
    x=cast(x).clip0()
    # IEEE sqrt followed by outward neighbor; verify bracketing of squares.
    a=np.maximum(0,DN(np.sqrt(x.l)));b=UP(np.sqrt(x.h))
    # two extra ulps ensure outward-product verification.
    a=np.maximum(0,DN(a));b=UP(b)
    assert np.all(UP(a*a)<=x.l+np.nextafter(0.,1.))
    assert np.all((np.maximum(0,DN(b*b))>=x.h) | (x.h<=np.finfo(float).tiny))
    return V(a,b)
def sq(x):return x*x
def divq(x,n):return x/cast(Q(n))
def posdot(a,b):
    a=a.clip0();b=b.clip0();n=a.l.shape[-1]
    g=gamma(4*n+20)
    # Dot and matrix product of nonnegative terms; no overflow/underflow at these scales.
    lo=np.matmul(a.l,b.l);hi=np.matmul(a.h,b.h)
    return V(np.maximum(0,DN(DN(lo/UP(1+g))-2.0**-900)),UP(UP(hi/DN(1-g))+2.0**-900))
def concat(vals,axis=0):return V(np.concatenate([x.l for x in vals],axis),np.concatenate([x.h for x in vals],axis))
def stack(vals,axis=0):return V(np.stack([x.l for x in vals],axis),np.stack([x.h for x in vals],axis))
def cumsum_pos(x):
    x=x.clip0();n=x.l.size;g=gamma(n+4)
    return V(np.maximum(0,DN(DN(np.cumsum(x.l)/UP(1+g))-2.0**-900)),UP(UP(np.cumsum(x.h)/DN(1-g))+2.0**-900))
def expneg(x):
    # 0<=x<64; y=x/64<=1. Alternating exp series through degrees16/17 plus exact sign.
    y=(x/1024).clip0();assert np.max(y.h)<1
    term=V(1.);acc=V(1.)
    for j in range(1,17):
        term=term*y/j
        acc=acc+term if j%2==0 else acc-term
    nxt=term*y/17
    out=V((acc-nxt).l,acc.h).clip0()
    for i in range(10):out=out*out
    return out


import norm as no
D=no.D
pi=V(cast(no.pl).l,cast(no.ph).h)
n=3/(4*pi)
sub=int(sys.argv[1]) if len(sys.argv)>1 else 16
assert sub in (8,16,32)
sh=np.array(D['shells'],dtype=np.int64)*sub;qc=np.array(D['qcells'],dtype=np.int64)*sub
assert np.all(np.diff(sh)>0) and np.all(np.diff(qc)>0) and sh[0]==qc[0]==0
Nsh=len(sh)-1;nT=int(sh[-1]);d=cast(Q(D['unit'])/sub)
W=json.load(open('ballmix_rational_candidate.json'))
radii=list(map(Q,W['radii']));mass=[Q(x,W['mass_den']) for x in W['mass_num']]
assert all(x>0 for x in radii) and all(w>=0 for w in mass) and sum(mass)==1
active=[(r,w) for r,w in zip(radii,mass) if w>0];assert max(r for r,w in active)<1
Cself=sum(w*z*(Q(3,2)/max(r,t)-Q(3,10)*min(r,t)**2/max(r,t)**3) for r,w in active for t,z in active)/2
Cback=Q(3,10)*sum(w*r*r for r,w in active)
assert Cself==Q(W['Cself_exact']) and Cback==Q(W['Cback_exact'])
bq=Q(W['b']);mubare=Q(W['mu_bare']);mu=cast(mubare-Cself);v0=2*cast(Cself)
assert (sq(V(nT)*d)/2-v0/2).l>mu.h
F0=V(np.array(D['F']))/cast(Q(D['scale_den']));F0l=F0.l.copy();F0h=F0.h.copy()
ns=stack([cast(x) for x in no.scales])[:,None,None]
ff=F0[0]*ns;F0l[0]=ff.l;F0h[0]=ff.h
gh=F0[1:]*cast(bq);F0l[1:]=gh.l;F0h[1:]=gh.h
F0=V(F0l,F0h)
B0=V(np.array(D['beta_int']))/cast(Q(10**9))
ci=D['c_int'];nci=[sum(int(ci[i][j])**2 for i in range(3)) for j in range(len(D['beta_int']))]
assert min(nci)>0 and min(D['beta_int'])>=0 and max(D['beta_int'])<=10**9
C0=V(np.array(ci))/sqrt(stack([cast(Q(x)) for x in nci]))
cc=C0[:,None,:]*C0[None,:,:]*B0[None,None,:]
XI=stack([(1-sqrt(cast(Q(3,5))))/2,cast(Q(1,2)),(1+sqrt(cast(Q(3,5))))/2])
WI=stack([cast(Q(5,18)),cast(Q(4,9)),cast(Q(5,18))])
amp=sqrt((8*pi*B0*(1-B0)).clip0())
# Exact characteristic function bounds: derivatives in q of each radial charge
# Fourier transform are bounded by the corresponding coordinate moments.
assert amp.h.max()<3 and (V(2*nT+2)*d).h<40
# For a uniform ball: E|X_1|=3r/8, E X_1²=r²/5.
Lglob=cast(sum(w*Q(3,8)*r for r,w in active))
M2glob=cast(sum(w*r*r/5 for r,w in active))
# sin/cos by interval range reduction and polynomial with exact Lagrange remainder.
def sincos(x):
 nround=np.rint((x.l+x.h)/float(pi.l)).astype(np.int64)
 y=x-V(nround)*pi/2
 assert y.abs().max_upper()<1
 y2=sq(y.abs())
 ts=y;ss=y;tc=V(np.ones_like(y.l));ccs=tc
 for j in range(1,13):
  ts=ts*y2/((2*j)*(2*j+1));tc=tc*y2/((2*j-1)*(2*j))
  ss=ss-ts if j%2 else ss+ts;ccs=ccs-tc if j%2 else ccs+tc
 se=float(cast(Q(1,math.factorial(26))).h);ce=float(cast(Q(1,math.factorial(25))).h)
 ss=ss+V(-se,se);ccs=ccs+V(-ce,ce)
 # n mod 4 gives exact quadrant rotation.
 q=nround%4
 sl=np.select([q==0,q==1,q==2],[ss.l,ccs.l,-ss.h],default=-ccs.h)
 sh=np.select([q==0,q==1,q==2],[ss.h,ccs.h,-ss.l],default=-ccs.l)
 cl=np.select([q==0,q==1,q==2],[ccs.l,-ss.h,-ccs.h],default=ss.l)
 ch=np.select([q==0,q==1,q==2],[ccs.h,-ss.l,-ccs.l],default=ss.h)
 return V(sl,sh),V(cl,ch)
def ball(x,want_deriv=False):
 x=x.clip0();small=x.h<=1.1;lo=np.zeros_like(x.l);hi=np.zeros_like(x.h);dl=np.zeros_like(x.l);dh=np.zeros_like(x.h)
 if np.any(small):
  y=x[small];z=sq(y);term=V(np.ones_like(y.l));acc=term
  for j in range(1,13):
   term=term*z/((2*j)*(2*j+3));acc=acc-term if j%2 else acc+term
  rem=term*z/(26*29)
  v=V((acc-rem).l,acc.h);lo[small]=v.l;hi[small]=v.h
  if want_deriv:
   t=y/5;ac=-t
   for j in range(2,13):
    t=t*z/(2*(j-1)*(2*j+3));ac=ac-t if j%2 else ac+t
   rem=t*z/(2*12*29);vv=V((ac-rem).l,ac.h);dl[small]=vv.l;dh[small]=vv.h
 if np.any(~small):
  y=x[~small];assert y.l.min()>1
  s,c=sincos(y);v=3*(s-y*c)/(sq(y)*y);lo[~small]=v.l;hi[~small]=v.h
  if want_deriv:
   dv=3*((sq(y)-3)*s+3*y*c)/sq(sq(y));dl[~small]=dv.l;dh[~small]=dv.h
 return (V(lo,hi),V(dl,dh)) if want_deriv else V(lo,hi)
def eta(q,want_deriv=False):
 ans=V(np.zeros_like(q.l));der=V(np.zeros_like(q.l))
 for r,w in active:
  if want_deriv:
   x,y=ball(q*cast(r),True);ans=ans+cast(w)*x;der=der+cast(w*r)*y
  else:ans=ans+cast(w)*ball(q*cast(r))
 return (ans,der) if want_deriv else ans
i=np.arange(2*nT+1);c=np.searchsorted(qc,i,side='right')-1
inside=c<len(D['beta_int']);c=np.minimum(c,len(D['beta_int'])-1)
A=(amp*C0)[:,c]*V(inside.astype(int))
B=cc[:,:,c]*V(inside.astype(int))
def gauss(y):
 q=(V(i)[:,None]+y*XI[None,:])*d
 res=y*d*(eta(q)*WI[None,:]).sum(1)
 # sixth derivative of eta bounded by sum weights*r^6 <=1
 err=float(cast(Q(1,2016000)*(Q(D['unit'])/sub)**7).h)
 return V(DN(res.l-err),UP(res.h+err))
def start(v):
 # Signed cumulative sum as difference of outward positive cumulative sums.
 def cs(x):
  x=x.clip0();nx=x.l.shape[-1];g=gamma(nx+4)
  return V(np.maximum(0,DN(DN(np.cumsum(x.l,axis=-1)/UP(1+g))-2.0**-900)),UP(UP(np.cumsum(x.h,axis=-1)/DN(1-g))+2.0**-900))
 cp=cs(v.clip0())-cs((-v).clip0())
 z=V(np.zeros(cp.l.shape[:-1]+(1,)))
 return concat([z,cp[...,:-1]],-1)[...,None]
P1=start(A*gauss(V(1.)))+stack([A*gauss(XI[j]) for j in range(3)],-1)
P2=start(B*sq(d)*(V(i)+cast(Q(1,2))))+stack([B*sq(d)*XI[j]*(V(i)+XI[j]/2) for j in range(3)],-1)
# Nonmonotonic signed characteristic function: local derivative/variation bounds.
e0=V(qc[:-1])*d;e1=V(qc[1:])*d;em=(e0+e1)/2;half=(e1-e0)/2
mid,der=eta(em,True)
Deta=V(np.minimum(Lglob.h,(der.abs()+M2glob*half).h))
Keta=V(np.minimum(1,(mid.abs()+Deta*half).h))
l1=amp*C0*eta(e0);r1=amp*C0*eta(e1);l2=cc*e0;r2=cc*e1
sup_per_cell=(amp*C0).abs()*Keta
var_per_cell=(amp*C0).abs()*Deta*(e1-e0)
def pad(x):
 return concat([x,V(np.zeros(x.l.shape[:-1]+(1,)))],-1)
def tailmax(x):return pad(V(np.maximum.accumulate(x.abs().h[...,::-1],axis=-1)[...,::-1]))
def tailint(x):
 v=x.abs();z=v.l.shape[-1];g=gamma(z+4)
 return pad(V(UP(UP(np.cumsum(v.h[...,::-1],axis=-1)[...,::-1]/DN(1-g))+2.0**-900)))
var1=var_per_cell+(pad(l1)[...,1:]-r1).abs()
var2=(l2-r2).abs()+(pad(l2)[...,1:]-r2).abs()
sup1=tailmax(sup_per_cell);sup2=tailmax(r2);int2=tailint(cc*(sq(e1)-sq(e0))/2)
# Shapes of functions at every aligned Gauss point.
ii,jj=np.repeat(np.arange(nT),3),np.tile(np.arange(3),nT)
tc=np.searchsorted(sh,ii,side='right')-1
t=(V(ii)+XI[jj])*d;wt=WI[jj]*d*t
def val(pos,c):
 x=(pos-V(sh[c]))/V(sh[c+1]-sh[c]);return F0[...,c]*(1-x)+F0[...,c+1]*x
T=val(V(ii)+XI[jj],tc);EL=F0[...,:-1];ER=F0[...,1:]
t0=V(sh[:-1])*d;t1=V(sh[1:])*d
# Explicit Gauss quadrature bound for t*kappa*Delta1; quadratic part exact.
assert F0.abs().max_upper()<10 and ((ER-EL)/(t1-t0)).abs().max_upper()<1000
km=2*3*10**2; kd=2*3*10*1000
Iqerr=float(cast(2*3*nT*(Q(D['unit'])/sub)**7/Q(2016000)*(20*km+6*(km+20*kd)+15*2*kd)*2*3).h)
print('independent Gauss I bound',Iqerr,'shells',Nsh,'sub',sub,flush=True)
def sdot(a,b):
 ap,am=a.clip0(),(-a).clip0();bp,bm=b.clip0(),(-b).clip0()
 return posdot(ap,bp)+posdot(am,bm)-posdot(ap,bm)-posdot(am,bp)
def ssq(x):return sq(x.abs())
o1=((0,1),(2,0));o2=((1,0),(0,2))
def kernel(S,T,o):
 return stack([sum((sdot(S[k,i].T,T[l,i]) for k,l in o),V(0.)) for i in range(3)])
# Conservative independent curvature upper, local distance/reach bounds, rectangle integration.
def curvature(j):
 gl=EL[...,j:j+1];gr=ER[...,j:j+1];width=t1[j]-t0[j]
 far=np.searchsorted(qc,np.maximum(0,np.maximum(sh[:-1]-sh[j+1],sh[j]-sh[1:])),side='right')-1
 far=np.minimum(far,len(qc)-1)
 # exact shell/cell reach geometry, include endpoints
 s0,s1=sh[j],sh[j+1];q0,q1=qc[:-1],qc[1:]
 reach=[(s0+q0,s1+q1),(np.maximum(0,np.maximum(q0-s1,s0-q1)),np.maximum(s1-q0,q1-s0))]
 w=(sq(t1)-sq(t0))/2;R=V(0.)
 for o in (o1,o2):
  ll=kernel(gl,EL,o)[:,0];lr=kernel(gl,ER,o)[:,0];rl=kernel(gr,EL,o)[:,0];rr=kernel(gr,ER,o)[:,0]
  kmx=V(np.maximum.reduce([ll.abs().h,lr.abs().h,rl.abs().h,rr.abs().h]))
  dmx=V(np.maximum(((rl-ll)/width).abs().h,((rr-lr)/width).abs().h))
  R=R+4*(sup1[:,far]*dmx*w).sum()
  R=R+(2*int2[...,far]*dmx[:,None,:]*dmx[None,:,:]*w+8*sup2[...,far]*kmx[:,None,:]*dmx[None,:,:]*w).sum()
  k1=t1*kmx;k2=t1*kmx[:,None,:]*kmx[None,:,:]
  for lo,hi in reach:
   mask=(sh[1:][None,:]>=lo[:,None])&(sh[:-1][None,:]<=hi[:,None])
   # Nonnegative upper arrays, maxima over all intersecting t-shells.
   max1=V(np.max(np.where(mask[None,:,:],k1.h[:,None,:],0),axis=-1))
   max2=V(np.max(np.where(mask[None,None,:,:],k2.h[:,:,None,:],0),axis=-1))
   R=R+(var1*max1).sum()+(var2*max2).sum()
 dg=((gr-gl)/width).abs()
 cg=max((dg[1]*gl[1].abs()).sum().max_upper(),(dg[1]*gr[1].abs()).sum().max_upper())
 ch=max((dg[2]*gl[2].abs()).sum().max_upper(),(dg[2]*gr[2].abs()).sum().max_upper())
 return 3*t1[j]+R/(4*sq(pi))+4*(V(cg)+V(ch))+2*t1[j]*ssq(dg[2]).sum()
loss=V(0.)
for j in range(Nsh):
 # Match source's physical step width, refine at sub32 if desired
 step=max(1,sub//16) if t0[j].h<2.4 else max(1,sub//8) if t0[j].h<3.4 else max(1,sub//4) if t0[j].h<5 else max(1,sub//2) if t0[j].h<9 else sub
 # Force subdivision aligning to shell; lower step conservatively if needed.
 while (sh[j+1]-sh[j])%step:step//=2
 ss=np.arange(sh[j],sh[j+1]+1,step);assert ss[-1]==sh[j+1]
 sv=V(ss)*d;fs=val(V(ss),np.full(len(ss),j))
 # Restrict memory by batches of at most 12 radial nodes.
 Ys=[]
 for u0 in range(0,len(ss),12):
  sel=slice(u0,u0+12);sidx=ss[sel];sx=sv[sel];F=fs[...,sel]
  u=kernel(F,T,o1);v=kernel(F,T,o2)
  im=ii[None,:]-sidx[:,None];mi=np.where(im<0,-im-1,im);mj=np.where(im<0,2-jj,jj);ip=ii[None,:]+sidx[:,None]
  d1=P1[:,ip,jj]-P1[:,mi,mj]
  d2=P2[:,:,ip,jj]-P2[:,:,mi,mj]
  I=((u-v)*d1*wt).sum(2).sum(0)
  I=I-((u[:,None]*u[None,:]-v[:,None]*v[None,:])*d2*wt).sum(3).sum(1).sum(0)
  I=I+V(-Iqerr,Iqerr)
  cg=ssq(F[1]).sum(0).sum(0);ch=ssq(F[2]).sum(0).sum(0)
  Y=sx*(mu-ssq(sx)/2+v0/2+cg-ch)-I/(4*sq(pi))
  Ys.append(Y)
 Y=concat(Ys)
 M=curvature(j);yy=(Y+V(0,float(M.h))*sq(V(step)*d)/8).clip0()
 s0,s1=sv[:-1],sv[1:]
 contrib=((s1-s0)*((2*s0+s1)*yy[:-1]+(s0+2*s1)*yy[1:])/6/(2*sq(pi))).sum()
 loss+=contrib
 if j%20==0:print('shell',j,'loss upper',float(loss.h),flush=True)
CH=cast(no.CH_hi*bq*bq)
E=mu-2*(V(0,float(loss.h))+CH)/n-cast(Cback)
floor=Q((Q.from_float(float(E.l))*10**5).__floor__(),10**5)
print(json.dumps({'loss_upper':float(loss.h),'CH_upper':float(CH.h),'lower_endpoint':float(E.l),'lower_floor':str(floor)}),flush=True)
