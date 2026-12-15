# SPDX-License-Identifier: Apache-2.0
"""Equivariant local-environment backflow, fixed tanh features with trainable readout."""
import numpy as np
from numba import njit
import neural as n
N=26; D=12; C=6; H=9; A=52
BETA=np.array([.35,1.,2.8])
# Reproducible, frozen feature projection; parameters optimized are c (6 x 9).
rng=np.random.default_rng(637881)
W=rng.normal(0,.7/np.sqrt(D),(D,H-1)); B=rng.normal(0,.5,H-1)
@njit(cache=True)
def features_from_q(x,q):
 return projected_features(x,q,W,B)
@njit(cache=True)
def projected_features(x,q,W,B):
 v=np.zeros((N,C,2))
 for k in range(n.NP):
  i=n.I[k];j=n.J[k];ch=n.CH[k]//2;dx=x[i,0]-x[j,0];dy=x[i,1]-x[j,1]
  s=N*(np.sin(np.pi*dx)**2+np.sin(np.pi*dy)**2)/np.pi**2;ux=np.sin(2*np.pi*dx)/(2*np.pi);uy=np.sin(2*np.pi*dy)/(2*np.pi)
  for z in range(3):
   f=np.exp(-BETA[z]*s);v[i,ch+z,0]+=f*ux;v[j,ch+z,0]-=f*ux;v[i,ch+z,1]+=f*uy;v[j,ch+z,1]-=f*uy
 h=np.ones((N,H));h[:,1:]=np.tanh(q@W+B)
 return v,h
@njit(cache=True)
def features(x):
 return features_from_q(x,n.descriptors(x))
@njit(cache=True)
def displacement(v,h,c):
 g=h@c.T
 out=np.zeros((N,2))
 for i in range(N):
  for z in range(C):
   for axis in range(2):
    out[i,axis]+=g[i,z]*v[i,z,axis]
 return out
@njit(cache=True)
def shift(x,c):
 v,h=features(x)
 return displacement(v,h,c)
@njit(cache=True)
def all_derivatives(x,c):
 return projected_derivatives(x,c,W,B)
@njit(cache=True)
def projected_derivatives(x,c,W,B):
 q=np.zeros((N,D));qj=np.zeros((N,D,A));ql=np.zeros((N,D));v=np.zeros((N,C,2));vj=np.zeros((N,C,2,A));vl=np.zeros((N,C,2))
 for k in range(n.NP):
  i=n.I[k];j=n.J[k];ch=n.CH[k];dx=x[i,0]-x[j,0];dy=x[i,1]-x[j,1];s=N*(np.sin(np.pi*dx)**2+np.sin(np.pi*dy)**2)/np.pi**2
  co=np.array([np.cos(2*np.pi*dx),np.cos(2*np.pi*dy)]);si=np.array([np.sin(2*np.pi*dx),np.sin(2*np.pi*dy)]);sg=N*si/np.pi;sl=2*N*co.sum();ss=np.dot(sg,sg);uv=si/(2*np.pi)
  for z in range(6):
   r=(s-n.CENTERS[z])/n.WIDTHS[z];f=.5*np.exp(-.5*r*r);fp=-r*f/n.WIDTHS[z];fpp=(r*r-1)*f/n.WIDTHS[z]**2;d=ch+z
   q[i,d]+=f;q[j,d]+=f;lap=2*(fpp*ss+fp*sl);ql[i,d]+=lap;ql[j,d]+=lap
   for a in range(2):
    g=fp*sg[a];qj[i,d,2*i+a]+=g;qj[i,d,2*j+a]-=g;qj[j,d,2*i+a]+=g;qj[j,d,2*j+a]-=g
  for z in range(3):
   d=ch//2+z;beta=BETA[z];f=np.exp(-beta*s);fp=-beta*f;fpp=beta*beta*f
   for a in range(2):
    fv=f*uv[a];v[i,d,a]+=fv;v[j,d,a]-=fv
    lap=2*((fpp*ss+fp*sl)*uv[a]+2*fp*sg[a]*co[a]-f*(2*np.pi)**2*uv[a]);vl[i,d,a]+=lap;vl[j,d,a]-=lap
    for k2 in range(2):
     g=fp*sg[k2]*uv[a]+(f*co[a] if k2==a else 0.)
     vj[i,d,a,2*i+k2]+=g;vj[i,d,a,2*j+k2]-=g;vj[j,d,a,2*i+k2]-=g;vj[j,d,a,2*j+k2]+=g
 h=np.ones((N,H));h[:,1:]=np.tanh(q@W+B);out=np.zeros((N,2));J=np.zeros((A,A));lap=np.zeros(A)
 for i in range(N):
  dj=W.T@qj[i];dl=ql[i]@W;hj=np.zeros((H,A));hl=np.zeros(H)
  for m in range(1,H):
   t=h[i,m];hp=1-t*t;hj[m]=hp*dj[m-1];hl[m]=hp*(dl[m-1]-2*t*np.dot(dj[m-1],dj[m-1]))
  g=c@h[i];gj=c@hj;gl=c@hl
  for z in range(C):
   for a in range(2):
    k=2*i+a;out[i,a]+=g[z]*v[i,z,a];J[k]+=g[z]*vj[i,z,a]+v[i,z,a]*gj[z];lap[k]+=g[z]*vl[i,z,a]+v[i,z,a]*gl[z]+2*np.dot(vj[i,z,a],gj[z])
 return out,J,lap,v,h,vj,vl
@njit(cache=True)
def derivatives(x,c):
 out,J,lap,v,h,vj,vl=all_derivatives(x,c)
 return out,J,lap,v,h
@njit(cache=True)
def parameter_obs(v,h,gy):
 o=np.zeros((C,H))
 for i in range(N):
  for c in range(C):
   dot=gy[2*i]*v[i,c,0]+gy[2*i+1]*v[i,c,1]
   for m in range(H):o[c,m]+=dot*h[i,m]
 return o.ravel()
