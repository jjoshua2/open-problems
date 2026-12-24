"""Exploratory thermodynamic scalar functional for alternate signed Coulomb smearing.
NO rigorous floor from this script: no outward interpolation or quadrature error here.
The finite/continuum operator inequality is in README.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np,sys,math,json,time
from scipy.optimize import minimize_scalar,minimize
from scipy.special import erf,gammainc
from pathlib import Path
import source_run as src
# only source numerical data and helper for kernel, not source lower/upper integration.
sub=int(sys.argv[1]) if len(sys.argv)>1 else 4
sh,qc,beta,c,F=src.certificate();d=src.UNIT/sub
sh,qc=sh*sub,qc*sub;nT=int(sh[-1]);K=len(sh)-1
XI,WI=src.XI,src.WI;MODES=src.MODES;pairs=[(i,l) for l in range(MODES) for i in range(l+1)]
amp=np.sqrt(8*np.pi*beta*(1-beta));cc=np.einsum('ic,lc->ilc',c,c)*beta
n=np.arange(2*nT+1);bc=np.searchsorted(qc,n,side='right')-1;inside=bc<len(beta);bc=np.minimum(bc,len(beta)-1)
A=(amp*c)[:,bc]*inside;BP=np.array([cc[i,l] for i,l in pairs])[:,bc]*inside
# R grid for uniform solid ball, and Gaussian baseline/control at a=.37.
radii=np.r_[np.linspace(.03,.90,50),.95,1.,1.1,1.2]
cand=[('gauss',.37)]+[('ball',float(r)) for r in radii]
def form(kind,R,x):
 if kind=='gauss':return np.exp(-(R*x)**2/8)
 x=R*x;z=x*x;ans=np.ones_like(x);m=abs(x)>.1
 ans[m]=3*(np.sin(x[m])-x[m]*np.cos(x[m]))/x[m]**3
 ans[~m]=1-z[~m]/10+z[~m]**2/280-z[~m]**3/15120+z[~m]**4/1330560
 return ans
def start(v):return np.concatenate([0*v[:,:1],np.cumsum(v,1)[:,:-1]],1)[:,:,None]
P1=[]
for kind,R in cand:
 gauss=lambda y:y*d*sum(w*form(kind,R,(n+y*x)*d) for x,w in zip(XI,WI))
 P1.append((start(A*gauss(1))+np.stack([A*gauss(y) for y in XI],2)).reshape(MODES,-1))
P1=np.stack(P1)
P2=(start(BP*d*d*(n+.5))+np.stack([BP*d*d*y*(n+y/2) for y in XI],2)).reshape(len(pairs),-1)
ii,x=np.repeat(np.arange(nT),3),np.tile(XI,nT);tc=np.searchsorted(sh,ii,side='right')-1
y=(ii+x-sh[tc])/(sh[tc+1]-sh[tc]);T=F[...,tc]*(1-y)+F[...,tc+1]*y
t=(ii+x)*d;wt=np.tile(WI,nT)*d*t;w3=wt*t/(2*np.pi**2)
scale=1/np.sqrt(2*(T[0]**2@w3).sum(1));F[0]*=scale[:,None,None];T[0]*=scale[:,None,None]
CH=(T[2]**2@w3).sum()
svals=[];price=[];linear=[];quad=[]
for j in range(K):
 gl,gr=F[...,j],F[...,j+1]
 # Coarse aligned 1/4 source base grid for numerical screening only.
 step=1 if sh[j]*d<3.4 else 2 if sh[j]*d<5 else 4
 while (sh[j+1]-sh[j])%step:step//=2
 ss=np.arange(sh[j],sh[j+1]+1,step)
 ends=[(src.kernel(gl,T,o),src.kernel(gr,T,o)) for o in [src.FORWARD,src.BACKWARD]]
 for k in ss:
  if svals and k*d==svals[-1]:continue
  z=(k-sh[j])/(sh[j+1]-sh[j])
  u,v=[(1-z)*x0+z*x1 for x0,x1 in ends]
  D1=P1[:,:,3*k:3*(k+nT)]-np.concatenate([P1[:,:,:3*k][:,:,::-1],P1[:,:,:3*(nT-k)]],2)
  D2=P2[:,3*k:3*(k+nT)]-np.concatenate([P2[:,:3*k][:,::-1],P2[:,:3*(nT-k)]],1)
  L=np.einsum('it,rit,t->r',u-v,D1,wt)
  P=sum((1+(i<l))*(u[i]*u[l]-v[i]*v[l])@(wt*D2[p]) for p,(i,l) in enumerate(pairs))
  fs=(1-z)*gl+z*gr
  svals.append(k*d);price.append((fs[1]**2).sum()-(fs[2]**2).sum());linear.append(L);quad.append(P)
 if j%30==0:print('screen shell',j,'/',K,flush=True)
s=np.array(svals);price=np.array(price);linear=np.array(linear).T;quad=np.array(quad)
# Piecewise-linear nodal occupation integral, exploratory, NOT a conservative upper envelope.
def integral_positive(Y):
 y0=Y[:-1].copy();y1=Y[1:].copy();s0=s[:-1].copy();s1=s[1:].copy()
 m=(y0<0)&(y1>0);s0[m]+= (s1[m]-s0[m])*(-y0[m])/(y1[m]-y0[m]);y0[m]=0
 m=(y0>0)&(y1<0);s1[m]=s0[m]+(s1[m]-s0[m])*y0[m]/(y0[m]-y1[m]);y1[m]=0
 y0=np.maximum(y0,0);y1=np.maximum(y1,0)
 return ((s1-s0)*((2*s0+s1)*y0+(s0+2*s1)*y1)).sum()/6/(2*np.pi**2)
N0=src.N0
# Gaussian control, same quadrature.
def gauss_f(b):
 ybase=s*(-s*s/2+b*b*price)-(b*linear[0]-b*b*quad)/(4*np.pi**2)
 selfcost=1/(math.sqrt(math.pi)*.37);bgcost=3*.37**2/8
 def g(mu):return mu-selfcost-bgcost-2/N0*(integral_positive(s*mu+ybase)+b*b*CH)
 muopt=minimize_scalar(lambda mu:-g(mu),bounds=(1,4),method='bounded')
 return -muopt.fun,muopt.x
go=minimize_scalar(lambda b:-gauss_f(b)[0],bounds=(.6,1.3),method='bounded')
print('Gaussian control',gauss_f(go.x),go.x,flush=True)
Lm=linear[1:];u=np.maximum(radii[:,None],radii[None,:]);v=np.minimum(radii[:,None],radii[None,:]);A=3/(2*u)-3*v*v/(10*u**3);bg=.3*radii*radii
# exact integral of positive linear interpolation and its derivative wrt each endpoint
def int_grad(Y):
 s0=s[:-1];d=np.diff(s);y0=Y[:-1];y1=Y[1:]
 lo=np.zeros_like(y0);hi=np.ones_like(y0)
 m=(y0<0)&(y1<0);hi[m]=0
 m=(y0<0)&(y1>0);lo[m]=-y0[m]/(y1[m]-y0[m])
 m=(y0>0)&(y1<0);hi[m]=y0[m]/(y0[m]-y1[m])
 def p0(u):return s0*(u-u*u/2)+d*(u*u/2-u**3/3)
 def p1(u):return s0*u*u/2+d*u**3/3
 g0=d*(p0(hi)-p0(lo))/(2*np.pi**2);g1=d*(p1(hi)-p1(lo))/(2*np.pi**2)
 grad=np.zeros_like(Y);grad[:-1]+=g0;grad[1:]+=g1
 return float(grad@Y),grad
def objective(x):
 w=x[:-2];b,mu=x[-2:]
 L=w@Lm
 Y=s*(mu-s*s/2+b*b*price)-(b*L-b*b*quad)/(4*np.pi**2)
 loss,g=int_grad(Y)
 val=mu-.5*w@A@w-bg@w-2/N0*(loss+b*b*CH)
 dw=-(A@w)-bg+2/N0*b/(4*np.pi**2)*(Lm@g)
 db=-2/N0*(g@(2*b*s*price-(L-2*b*quad)/(4*np.pi**2))+2*b*CH)
 dm=1-2/N0*(g@s)
 return -val,-np.r_[dw,db,dm]
edges=np.r_[0,(radii[:-1]+radii[1:])/2,np.inf]
sigma=.37/2
# Maxwell radial probability for Gaussian charge of component std a/2.
cdf=np.ones_like(edges);f=np.isfinite(edges);z=edges[f]/sigma
cdf[f]=gammainc(2.5,z*z/2)
w0=np.diff(cdf);w0=np.maximum(0,w0);w0/=w0.sum()
x0=np.r_[w0,1.,2.679]
print('Gaussian ball-mixture discretization',-objective(x0)[0],flush=True)
def constr(x):return x[:-2].sum()-1
gradcon=np.r_[np.ones(len(radii)),0,0]
res=minimize(objective,x0,jac=True,method='SLSQP',bounds=[(0,1)]*len(radii)+[(.6,1.4),(1,4)],constraints={'type':'eq','fun':constr,'jac':lambda _:gradcon},options={'ftol':1e-12,'maxiter':600})
print(json.dumps({'success':bool(res.success),'message':str(res.message),'iterations':int(res.nit),'lower_functional_exploratory':-float(res.fun),'b':float(res.x[-2]),'mu_bare':float(res.x[-1]),'ball_radii':radii.tolist(),'ball_weights':res.x[:-2].tolist()}),flush=True)
