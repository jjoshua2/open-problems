"""Continuum H4 rectangular electrostatic lower; outward interval 3D box cover.
All lengths in bohr, fixed nuclei, exact input decimal geometries."""
from ival import I,D,U,pos
from fractions import Fraction as F
import numpy as np,math,json,sys
from scipy.optimize import minimize
from itertools import product
def get(x):return I.rational(x)
def root(x):
 x=pos(x);zero=x.h<1e-290;z=I(np.where(zero,1,x.l),np.where(zero,1,x.h)).sqrt()
 return I(np.where(zero,0,z.l),np.where(zero,1e-144,z.h))
def cl(t):return I(np.maximum(0,np.minimum(2,t.l)),np.maximum(0,np.minimum(2,t.h)))
def powi(t,n):
 z=I(1)
 for _ in range(n):z=z*t
 return z
def h(t,kind):
 t=cl(t)
 return (I(1)-t/2).sq() if kind=='shell' else powi(I(2)-t,4)*(t.sq()+8*t+10)/160
def deriv(t,kind):
 t=cl(t)
 return I(1)-t/2 if kind=='shell' else 3*powi(I(2)-t,3)*(t.sq()+6*t+4)/80
def unit_ratio(a,b):
 # a signed coordinate interval, b other-coordinate squared interval.
 lo,hi=a.l,a.h
 def r(x,y):
  z=root(I(x).sq()+I(y));zero=z.l<=0;safe=I(np.where(zero,1,z.l),np.where(zero,1,z.h))
  v=I(x)/safe
  return I(np.where(zero,-1,v.l),np.where(zero,1,v.h))
 l1=r(lo,b.l); l2=r(lo,b.h);h1=r(hi,b.l);h2=r(hi,b.h)
 lo=np.where(lo<0,l1.l,l2.l);hi=np.where(hi>0,h1.h,h2.h)
 return I(np.maximum(-1,lo),np.minimum(1,hi))
def bern(t,n,j):
 if j<0 or j>n:return I(np.zeros(t.l.shape))
 return math.comb(n,j)*powi(t,j)*powi(I(1)-t,n-j)
def profile(t,cs,kind):
 # t = radius/a, s=t/2. Bernstein P>=0, P(0)=1 ensures cusp.
 s=cl(t)/2;n=len(cs)-1
 P=sum((get(c)*bern(s,n,j) for j,c in enumerate(cs)),I(0))
 dp=sum((n*get(cs[j+1]-cs[j])*bern(s,n-1,j) for j in range(n)),I(0))
 Dp=sum((get(F(n,j)*(1-cs[j]))*bern(s,n-1,j-1) for j in range(1,n+1)),I(0))
 return P,dp,Dp
def evaluate_boxes(lo,hi,centers,a,cs,kind):
 # shape [boxes,4 sites], individual nuclear singularity treated by norm.
 xyz=[I(lo[:,k,None],hi[:,k,None])-centers[k] for k in range(3)]
 squares=[x.sq() for x in xyz];r=root(sum(squares,I(0)));ti=r/get(a);tt=cl(ti)
 w0=I(np.maximum(0,h(I(np.minimum(2,ti.h)),kind).l),np.maximum(0,h(I(np.maximum(0,np.minimum(2,ti.l))),kind).h))
 P,dp,Dp=profile(tt,cs,kind)
 w=w0*P;w=I(np.maximum(0,w.l),np.maximum(0,w.h));w=I(np.where(ti.l>=2,0,w.l),np.where(ti.l>=2,0,w.h))
 # -g''-2g'/r+2h/r = [d*P - h*P'/2 + h*(1-P)/s]/a
 dh=I(np.maximum(0,deriv(I(np.minimum(2,ti.h)),kind).l),np.maximum(0,deriv(I(np.maximum(0,np.minimum(2,ti.l))),kind).h))
 d=dh*P-w0*dp/2+w0*Dp
 du=I(np.where(ti.l>=2,0,d.h)).sum(1)/(2*get(a))
 unit=[unit_ratio(xyz[k],sum((squares[j] for j in range(3) if j!=k),I(0))) for k in range(3)]
 singular=r.l<=0
 v=[]
 for z in unit:
  g=w*z;v.append(I(np.where(singular,0,g.l),np.where(singular,0,g.h)))
 def vmax(mask):
  vv=[]
  for g in v:
   q=I(np.where(mask,g.l,0),np.where(mask,g.h,0)).sum(1);vv.append(I(np.maximum(abs(q.l),abs(q.h))).sq())
  return root(sum(vv,I(0)))
 full=vmax(np.ones(w.l.shape,dtype=bool))+I(np.where(singular,w.h,0)).sum(1)
 # omit strongest site, retaining its norm as triangle contribution
 ind=np.argmax(w.h+10*singular,axis=1);mask=np.ones(w.l.shape,dtype=bool);mask[np.arange(len(mask)),ind]=False
 other=vmax(mask)+I(w.h[np.arange(len(mask)),ind])+I(np.where(singular&mask,w.h,0)).sum(1)
 nrm=I(0,np.minimum(np.minimum(full.h,other.h),I(w.h).sum(1).h))
 return (du+nrm.sq()/2).h
def const(rx,ry,a,kind):
 dx=get(rx);dy=get(ry);diag=root(dx.sq()+dy.sq())
 # E_nuc - cloud reference constant - electronic self.
 # each axis and diagonal have two pairs; total / four electrons.
 return -get(F(1) if kind=='shell' else F(6,5))/get(a)+sum((2*h(d/get(a),kind)/d for d in [dx,dy,diag]),I(0))/4
def evaluate(rx,ry,a,cs,kind,refine=3,slack=0.001):
 rx,ry,a=map(F,[rx,ry,a]);cs=list(map(F,cs))
 # symmetry around x,y,z=0, centers at +/- Lx/2,+/-Ly/2,0
 cen=[(sx*rx/2,sy*ry/2,F(0)) for sx,sy in product([-1,1],repeat=2)]
 centers=[I(np.array([get(c[k]).l for c in cen])[None,:],np.array([get(c[k]).h for c in cen])[None,:]) for k in range(3)]
 # Outside this rectangle, compact support does not intersect any site.
 ext=[math.ceil(4*(rx/2+2*a)),math.ceil(4*(ry/2+2*a)),math.ceil(4*2*a)]
 lo=np.array(list(product(*(range(n) for n in ext))),float)/4;hi=lo+.25
 discarded=0.;count=0;levelinfo=[]
 offs=np.array(list(product([0,.5],repeat=3)))
 for level in range(refine+1):
  upper=np.concatenate([evaluate_boxes(lo[k:k+4000],hi[k:k+4000],centers,a,cs,kind) for k in range(0,len(lo),4000)])
  count+=len(lo);upt=max(discarded,float(upper.max()));levelinfo.append([level,len(lo),upt])
  if level==refine:break
  # A sampled point gives a numerical threshold ONLY to choose refinement.
  # Discarded cells' upper endpoints are retained in the final maximum.
  n=min(48,len(lo));idx=np.argpartition(upper,-n)[-n:];mid=(lo[idx]+hi[idx])/2
  pts=evaluate_boxes(mid,mid,centers,a,cs,kind);threshold=float(np.max(pts))+slack
  keep=upper>threshold
  if np.any(~keep):discarded=max(discarded,float(upper[~keep].max()))
  if not np.any(keep):break
  step=(hi[keep]-lo[keep]);lo=(lo[keep,None,:]+step[:,None,:]*offs).reshape(-1,3);hi=lo+np.repeat(step/2,8,axis=0)
 C=const(rx,ry,a,kind);floor=(C-I(upt)).l
 lower=F(math.floor(float(floor)*1e6-1e-6),10**6)
 return dict(rx=str(rx),ry=str(ry),a=str(a),coefficients=list(map(str,cs)),kind=kind,lower=float(lower),lower_rational=str(lower),Q_upper=upt,const_lower=float(C.l),boxes=count,levels=levelinfo)
def fit(rx,ry,a,kind,n=4):
 rx,ry,a=map(float,[rx,ry,a]);cen=np.array([(sx*rx/2,sy*ry/2,0) for sx,sy in product([-1,1],repeat=2)])
 # Numerical screen only. Dense sampling around the nuclei, plus grid.
 rng=np.random.default_rng(1)
 ext=np.array([rx/2+2*a,ry/2+2*a,2*a])
 points=np.array(list(product(*(np.arange(0,l+.05,.18) for l in ext))))
 near=np.concatenate([center+rng.normal(size=(2000,3))*.25 for center in cen]);points=np.concatenate([points,near])
 dr=points[:,None,:]-cen[None,:,:];r=np.linalg.norm(dr,axis=2)
 t=np.clip(r/a,0,2);s=t/2
 if kind=='ball':
  h=(2-t)**4*(t*t+8*t+10)/160;d=3*(2-t)**3*(t*t+6*t+4)/80
 else:h=(1-s)**2;d=1-s
 def bn(k,j):
  if j<0 or j>k:return np.zeros_like(s)
  return math.comb(k,j)*s**j*(1-s)**(k-j)
 bn0=np.stack([bn(n,j) for j in range(n+1)],axis=-1);db=np.stack([n*(bn(n-1,j-1)-bn(n-1,j)) for j in range(n+1)],axis=-1)
 D=np.stack([np.zeros_like(s)]+[n/j*bn(n-1,j-1) for j in range(1,n+1)],axis=-1)
 unit=dr/np.maximum(r[...,None],1e-100)
 G=np.einsum('psk,ps,psj->pkj',unit,h,bn0)
 L=np.sum(d[...,None]*bn0-h[...,None]*db/2-h[...,None]*D,axis=1)/(2*a)
 K=np.sum(h[...,None]*D,axis=(1,2))/(2*a)
 def f(c,I=None):
  if I is None:I=slice(None)
  g=np.einsum('pkj,j->pk',G[I],c);return .5*(g*g).sum(1)+L[I]@c+K[I],np.einsum('pkj,pk->pj',G[I],g)+L[I]
 c=np.ones(n+1);v,_=f(c);cap=float(v.max());active=set(np.argsort(v)[-150:].tolist())
 for step in range(12):
  I=np.array(sorted(active));c0=np.r_[c[1:],cap]
  def con(z):return z[-1]-f(np.r_[1,z[:-1]],I)[0]
  def jac(z):return np.column_stack((-f(np.r_[1,z[:-1]],I)[1][:,1:],np.ones(len(I))))
  res=minimize(lambda z:z[-1],c0,method='SLSQP',jac=lambda z:np.r_[np.zeros(n),1.],bounds=[(0,4)]*n+[(None,None)],constraints=[{'type':'ineq','fun':con,'jac':jac}],options={'maxiter':200,'ftol':1e-10})
  c=np.r_[1,res.x[:-1]];cap=res.x[-1];v,_=f(c)
  top=np.argsort(v)[-100:];active.update(top.tolist())
  if v.max()-cap<1e-6:break
 cs=[F(round(float(x)*10000),10000) for x in c]
 print('fit',rx,ry,a,kind,cs,'Q',float(v.max()),flush=True)
 return cs
if __name__=='__main__':
 rx,ry=sys.argv[1:3];a=F(sys.argv[3]);kind=sys.argv[4];n=int(sys.argv[5]) if len(sys.argv)>5 else 4
 cs=fit(rx,ry,a,kind,n);out=evaluate(rx,ry,a,cs,kind,4,.0005)
 print(out,flush=True);json.dump(out,open(f'poly_{rx}_{ry}_{str(a).replace("/","-")}_{kind}.json','w'),indent=2)
