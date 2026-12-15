# SPDX-License-Identifier: Apache-2.0
# CPU VMC evaluator; Slater-Jastrow-backflow basis and density-transferred
# initialization adapted from patunz/qmbl-heg2d (Apache-2.0). See README.
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1';os.environ['NUMBA_NUM_THREADS']='4'
import argparse, json, math, time, platform
import bf_features as bf
import numpy as np
from scipy.special import erfc
from numba import njit, prange
N=26; M=13
K=2*np.pi*np.array([(0,1),(1,0),(1,-1),(1,1),(0,2),(2,0)],dtype=float)
SHELLS=(1,2,4,5,8,9,10,13)
g=[];sh=[]
for i in range(-4,5):
 for j in range(-4,5):
  if i*i+j*j in SHELLS and (i>0 or (i==0 and j>0)):
   g.append([i,j]);sh.append(SHELLS.index(i*i+j*j))
G=2*np.pi*np.array(g,dtype=float);SH=np.array(sh)
a=3.5;R=np.array([(i,j) for i in range(-2,3) for j in range(-2,3)],float)
rr=np.linalg.norm(R,axis=1);real_self=np.sum(erfc(a*rr[rr>0])/rr[rr>0])
rg=np.array([(i,j) for i in range(-7,8) for j in range(-7,8) if i>0 or (i==0 and j>0)],float)*2*np.pi
norm=np.linalg.norm(rg,axis=1);w=2*np.pi*erfc(norm/(2*a))/norm
CONST=N/2*real_self-N*a/np.sqrt(np.pi)-N*N*np.sqrt(np.pi)/a
keep=w>1e-15;RG=rg[keep];W=w[keep]
L=np.sqrt(N*np.pi)*50
@njit(cache=True,inline='always')
def poly(c,t):
 if t>=1.:return 0.
 v=0.
 for i in range(len(c)-1,-1,-1):v=v*t+c[i]
 return (t-1.)**3*v
@njit(cache=True)
def original_terms(x,uc,ec,p):
 y=x.copy();J=0.
 for i in range(N):
  for j in range(i):
   dx=x[i,0]-x[j,0];dy=x[i,1]-x[j,1];dx-=np.rint(dx);dy-=np.rint(dy)
   t=2*np.sqrt(dx*dx+dy*dy);s=int((i<M)!=(j<M));u=poly(uc[s],t);e=poly(ec[s],t);J+=u
   y[i,0]+=e*dx;y[j,0]-=e*dx;y[i,1]+=e*dy;y[j,1]-=e*dy
 J+=0.5*p[16]*np.sum((y-x)**2)
 for k in range(len(G)):
  re=0.;im=0.;rs=0.;is_=0.
  for i in range(N):
   ph=x[i,0]*G[k,0]+x[i,1]*G[k,1];co=np.cos(ph);si=np.sin(ph);re+=co;im+=si;sg=1. if i<M else -1.;rs+=sg*co;is_+=sg*si
  J+=p[SH[k]]*(re*re+im*im-N)+p[8+SH[k]]*(rs*rs+is_*is_-N)
 return y,J
@njit(cache=True)
def slater(y,J):
 sign=1.
 for s in range(2):
  mat=np.ones((M,M))
  for i in range(M):
   for k in range(6):
    ph=y[s*M+i,0]*K[k,0]+y[s*M+i,1]*K[k,1];mat[i,k+1]=np.cos(ph);mat[i,k+7]=np.sin(ph)
  sg,l=np.linalg.slogdet(mat);sign*=sg;J+=l
 return sign,J
@njit(cache=True)
def logpsi(x,uc,ec,p,bc):
 y,J=original_terms(x,uc,ec,p)
 return slater(y+bf.shift(x,bc),J)
@njit(cache=True)
def potential(x):
 v=CONST
 for i in range(N):
  for j in range(i):
   dx=x[i,0]-x[j,0];dy=x[i,1]-x[j,1];dx-=np.rint(dx);dy-=np.rint(dy)
   for k in range(len(R)):
    xx=dx+R[k,0];yy=dy+R[k,1];r=np.sqrt(xx*xx+yy*yy);v+=math.erfc(a*r)/r
 for k in range(len(RG)):
  re=0.;im=0.
  for i in range(N):
   ph=x[i,0]*RG[k,0]+x[i,1]*RG[k,1];re+=np.cos(ph);im+=np.sin(ph)
  v+=W[k]*(re*re+im*im)
 return v
@njit(cache=True,inline='always')
def poly_d(c,t):
 if t>=1.:return 0.,0.,0.
 p=0.;d=0.;dd=0.
 for i in range(len(c)-1,-1,-1):
  dd=dd*t+2*d;d=d*t+p;p=p*t+c[i]
 z=t-1;return z**3*p,2*(3*z*z*p+z**3*d),4*(6*z*p+6*z*z*d+z**3*dd)
@njit(cache=True)
def kinetic_with_grad(x,u,c,p,bc):
 kin,t,g,gy,v,h,vj,vl=kinetic_detail(x,u,c,p,bc,bf.W,bf.B)
 return kin,t,g,bf.parameter_obs(v,h,gy)
@njit(cache=True)
def kinetic_detail(x,u,c,p,bc,proj,bias):
 y=x.copy();J=np.eye(2*N);ly=np.zeros(2*N);gj=np.zeros(2*N);lj=0.
 for i in range(N):
  for j in range(i):
   dx=x[i,0]-x[j,0];dy=x[i,1]-x[j,1];dx-=np.rint(dx);dy-=np.rint(dy);r=np.sqrt(dx*dx+dy*dy);t=2*r
   if t>=1.:continue
   s=int((i<M)!=(j<M));_,up,upp=poly_d(u[s],t);eta,ep,epp=poly_d(c[s],t)
   d=np.array([dx,dy]);lj+=2*(upp+up/r)
   for a in range(2):
    q=up*d[a]/r;gj[2*i+a]+=q;gj[2*j+a]-=q;y[i,a]+=eta*d[a];y[j,a]-=eta*d[a]
    v=2*(epp+3*ep/r)*d[a];ly[2*i+a]+=v;ly[2*j+a]-=v
    for b in range(2):
     v=ep*d[a]*d[b]/r
     if a==b:v+=eta
     J[2*i+a,2*i+b]+=v;J[2*j+a,2*j+b]+=v;J[2*i+a,2*j+b]-=v;J[2*j+a,2*i+b]-=v
 F=(y-x).ravel();JF=J-np.eye(2*N);w3=p[16];gj+=w3*(JF.T@F);lj+=w3*(np.sum(JF*JF)+np.dot(F,ly))
 for k in range(len(G)):
  re=0.;im=0.;rs=0.;is_=0.;cs=np.empty(N);ss=np.empty(N)
  for i in range(N):
   ph=x[i,0]*G[k,0]+x[i,1]*G[k,1];cs[i]=np.cos(ph);ss[i]=np.sin(ph);re+=cs[i];im+=ss[i];sg=1. if i<M else -1.;rs+=sg*cs[i];is_+=sg*ss[i]
  w=p[SH[k]];ws=p[8+SH[k]];k2=np.sum(G[k]**2);lj+=-2*k2*(w*(re*re+im*im-N)+ws*(rs*rs+is_*is_-N))
  for i in range(N):
   for a in range(2):
    sg=1. if i<M else -1.;gj[2*i+a]+=2*(w*(im*cs[i]-re*ss[i])+ws*sg*(is_*cs[i]-rs*ss[i]))*G[k,a]
 delta,dJ,dl,bfv,bfh,vj,vl=bf.projected_derivatives(x,bc,proj,bias);y+=delta;J+=dJ;ly+=dl
 gy=np.zeros(2*N);H=np.zeros((2*N,2*N))
 for s in range(2):
  mat=np.ones((M,M));dmat=np.zeros((2,M,M));ddmat=np.zeros((2,2,M,M))
  for i in range(M):
   for k in range(6):
    ph=y[s*M+i,0]*K[k,0]+y[s*M+i,1]*K[k,1];co=np.cos(ph);si=np.sin(ph);mat[i,k+1]=co;mat[i,k+7]=si
    for a in range(2):
     dmat[a,i,k+1]=-si*K[k,a];dmat[a,i,k+7]=co*K[k,a]
     for b in range(2):
      ddmat[a,b,i,k+1]=-co*K[k,a]*K[k,b];ddmat[a,b,i,k+7]=-si*K[k,a]*K[k,b]
  inv=np.linalg.inv(mat);D=np.zeros((2,M,M))
  for a in range(2):D[a]=dmat[a]@inv
  for i in range(M):
   for a in range(2):
    ii=2*(s*M+i)+a;gy[ii]=D[a,i,i]
    for j in range(M):
     for b in range(2):
      jj=2*(s*M+j)+b;v=-D[a,i,j]*D[b,j,i]
      if i==j:
       for k in range(M):v+=ddmat[a,b,i,k]*inv[k,i]
      H[ii,jj]=v
 gx=J.T@gy+gj;lap=np.sum(H*(J@J.T))+np.dot(gy,ly)+lj
 return -0.5*(lap+np.dot(gx,gx))/(L*L*N),0.5*np.dot(gx,gx)/(L*L*N),gx,gy,bfv,bfh,vj,vl
