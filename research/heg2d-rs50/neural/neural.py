# SPDX-License-Identifier: Apache-2.0
"""Smooth spin-symmetric local-environment neural Jastrow with analytic derivatives."""
import baseline as b
import numpy as np
from numba import njit, prange
N=26; M=13; D=12; L=b.L
CENTERS=np.array([.18,.55,1.05,1.8,3.,5.]); WIDTHS=np.array([.23,.34,.50,.75,1.1,1.6])
I,J=np.triu_indices(N,1); NP=len(I); CH=((I<M)!=(J<M)).astype(np.int64)*6
@njit(cache=True)
def descriptors(x):
 q=np.zeros((N,D))
 for k in range(NP):
  i=I[k];j=J[k];ch=CH[k];dx=x[i,0]-x[j,0];dy=x[i,1]-x[j,1]
  s=N*(np.sin(np.pi*dx)**2+np.sin(np.pi*dy)**2)/np.pi**2
  for z in range(6):
   f=.5*np.exp(-.5*((s-CENTERS[z])/WIDTHS[z])**2);q[i,ch+z]+=f;q[j,ch+z]+=f
 return q
@njit(cache=True)
def correction(x,w,bb,a):
 q=descriptors(x);return np.sum(np.tanh(q@w+bb)@a)
@njit(cache=True)
def corr_derivs(x,w,bb,a):
 H=len(a);q=np.zeros((N,D));dqx=np.zeros((NP,D));dqy=np.zeros((NP,D));dql=np.zeros((NP,D))
 for k in range(NP):
  i=I[k];j=J[k];ch=CH[k];dx=x[i,0]-x[j,0];dy=x[i,1]-x[j,1]
  s=N*(np.sin(np.pi*dx)**2+np.sin(np.pi*dy)**2)/np.pi**2
  sx=N*np.sin(2*np.pi*dx)/np.pi;sy=N*np.sin(2*np.pi*dy)/np.pi
  sl=2*N*(np.cos(2*np.pi*dx)+np.cos(2*np.pi*dy));ss=sx*sx+sy*sy
  for z in range(6):
   v=(s-CENTERS[z])/WIDTHS[z];f=.5*np.exp(-.5*v*v);fp=-v*f/WIDTHS[z];fpp=(v*v-1)*f/WIDTHS[z]**2
   q[i,ch+z]+=f;q[j,ch+z]+=f;dqx[k,ch+z]=fp*sx;dqy[k,ch+z]=fp*sy;dql[k,ch+z]=fpp*ss+fp*sl
 h=np.tanh(q@w+bb);hp=(1-h*h)*a;hpp=-2*h*hp
 zx=dqx@w;zy=dqy@w;zl=dql@w
 selfx=np.zeros((N,H));selfy=np.zeros((N,H));other2=np.zeros((N,H));grad=np.zeros((N,2));lap=0.
 for k in range(NP):
  i=I[k];j=J[k]
  for z in range(H):
   gx=zx[k,z];gy=zy[k,z];g2=gx*gx+gy*gy
   selfx[i,z]+=gx;selfx[j,z]-=gx;selfy[i,z]+=gy;selfy[j,z]-=gy;other2[i,z]+=g2;other2[j,z]+=g2
   hsum=hp[i,z]+hp[j,z];gx*=hsum;gy*=hsum
   grad[i,0]+=gx;grad[j,0]-=gx;grad[i,1]+=gy;grad[j,1]-=gy;lap+=2*hsum*zl[k,z]
 lap+=np.sum(hpp*(selfx*selfx+selfy*selfy+other2))
 obs=np.concatenate((np.sum(h,axis=0),np.sum(hp,axis=0),(q.T@hp).ravel()))
 return grad.ravel(),lap,obs
@njit(cache=True)
def logamp(x,u,c,p,w,bb,a):
 return b.logpsi(x,u,c,p)[1]+correction(x,w,bb,a)
@njit(cache=True)
def energy_obs(x,u,c,p,w,bb,a):
 t,_,g=b.kinetic_with_grad(x,u,c,p);gg,ll,obs=corr_derivs(x,w,bb,a)
 E=t+b.potential(x)/(L*N)-(ll+2*np.dot(g,gg)+np.dot(gg,gg))/(2*L*L*N)
 return E,obs
@njit(cache=True,parallel=True)
def sample(seeds,starts,u,c,p,w,bb,a,burn,n,thin,step,adapt):
 H=len(a);E=np.empty((len(seeds),n));O=np.empty((len(seeds),n,(D+2)*H));acc=np.empty(len(seeds));ends=starts.copy();steps=np.empty(len(seeds))
 for ch in prange(len(seeds)):
  np.random.seed(seeds[ch]);x=starts[ch].copy();l=logamp(x,u,c,p,w,bb,a);ok=0;burnok=0;delta=step
  for k in range(burn+n*thin):
   y=(x+np.random.normal(0.,delta,(N,2)))%1.;l1=logamp(y,u,c,p,w,bb,a)
   if np.log(np.random.random())<2*(l1-l):
    x=y;l=l1
    if k<burn:burnok+=1
    else:ok+=1
   if adapt and k<burn and (k+1)%200==0:
    delta*=np.exp(.25*(burnok/200-.5));burnok=0
   if k>=burn and (k-burn)%thin==0:
    j=(k-burn)//thin;E[ch,j],O[ch,j]=energy_obs(x,u,c,p,w,bb,a)
  ends[ch]=x;acc[ch]=ok/(n*thin);steps[ch]=delta
 return E,O,acc,ends,steps
