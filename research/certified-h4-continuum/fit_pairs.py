"""Numerical minimax screen of radial supersolutions against four-electron
configurations retaining the residual pair potential. No evidence from the
screen is used as a certificate; output rational coefficients only."""
import sys,json,math,subprocess
from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize
from itertools import product
def fit(rx,ry,a,n=4,iters=30):
 rx,ry,a=map(float,[rx,ry,a]);cen=np.array([(sx*rx/2,sy*ry/2,0) for sx,sy in product([-1,1],repeat=2)])
 ext=np.array([rx/2+2*a,ry/2+2*a,2*a])
 octant=np.array(list(product(*(np.arange(0,l+.05,.14) for l in ext))))
 # Include points near singularities but never use a point exactly at a nucleus.
 rng=np.random.default_rng(19)
 near=np.concatenate([np.abs(center+rng.normal(size=(800,3))*.17) for center in cen])
 octant=np.unique(np.round(np.concatenate([octant,near]),8),axis=0)
 signs=np.array(list(product([-1,1],repeat=3)));points=(octant[:,None,:]*signs[None,:,:]).reshape(-1,3)
 points=np.concatenate([points,[[10*a+rx,0,0]]])
 dr=points[:,None,:]-cen[None,:,:];r=np.linalg.norm(dr,axis=2)
 t=np.clip(r/a,0,2);s=t/2;h=(2-t)**4*(t*t+8*t+10)/160;d=3*(2-t)**3*(t*t+6*t+4)/80
 def bn(k,j):
  if j<0 or j>k:return np.zeros_like(s)
  return math.comb(k,j)*s**j*(1-s)**(k-j)
 bn0=np.stack([bn(n,j) for j in range(n+1)],axis=-1);db=np.stack([n*(bn(n-1,j-1)-bn(n-1,j)) for j in range(n+1)],axis=-1)
 D=np.stack([np.zeros_like(s)]+[n/j*bn(n-1,j-1) for j in range(1,n+1)],axis=-1)
 unit=dr/np.maximum(r[...,None],1e-100)
 G=np.einsum('psk,ps,psj->pkj',unit,h,bn0);L=np.sum(d[...,None]*bn0-h[...,None]*db/2-h[...,None]*D,axis=1)/(2*a);K=np.sum(h[...,None]*D,axis=(1,2))/(2*a)
 def f(c,J=None):
  if J is None:J=slice(None)
  g=np.einsum('pkj,j->pk',G[J],c);return .5*(g*g).sum(1)+L[J]@c+K[J],np.einsum('pkj,pk->pj',G[J],g)+L[J]
 def pair(X):
  r=np.linalg.norm(X[:,None,:]-X[None,:,:],axis=2);t=np.minimum(r/a,2)
  return (2-t)**4*(t*t+8*t+10)/160/np.maximum(r,1e-6)
 def screen(c):
  q,_=f(c);qo=q[:-1:8]
  top=np.argsort(-qo)
  # Retain the highest values plus spatially distinct choices, including
  # somewhat lower-Q points that may avoid a pair penalty.
  pick=list(top[:16])
  for i in top[:1500]:
   if len(pick)>=32:break
   if min(np.linalg.norm(octant[i]-octant[j]) for j in pick)>.25:pick.append(int(i))
  J=np.r_[(np.array(pick)[:,None]*8+np.arange(8)[None,:]).ravel(),len(points)-1]
  J=J[np.argsort(-q[J])];V=pair(points[J]);V[np.where(J==len(points)-1)[0],:]=0;V[:,np.where(J==len(points)-1)[0]]=0
  Q=np.round(q[J]*1e6).astype(np.int64);W=np.minimum(np.round(V*1e6),10**12).astype(np.int64)
  inp=str(len(J))+'\n'+' '.join(map(str,Q))+'\n'+'\n'.join(' '.join(map(str,w)) for w in W)+'\n'
  best,i,j,k,l,_=map(int,subprocess.run(['./discrete_min'],input=inp,text=True,capture_output=True,check=True).stdout.split())
  ids=tuple(sorted(J[[i,j,k,l]].tolist()));x=points[list(ids)];w=pair(x);w[np.where(np.array(ids)==len(points)-1)[0],:]=0;w[:,np.where(np.array(ids)==len(points)-1)[0]]=0
  return -best/1e6,ids,float(np.triu(w,1).sum())
 c=np.array([1,1.835,0,4,4]);cap,ids,w=screen(c);active={ids:w}
 for i in range(iters):
  J=np.array(list(active));W=np.array(list(active.values()))
  def evaluate(z):
   v,g=f(np.r_[1,z[:-1]],J.ravel());return v.reshape(-1,4).sum(1)-W,g.reshape(len(J),4,n+1).sum(1)
  def con(z):return z[-1]-evaluate(z)[0]
  def jac(z):return np.column_stack((-evaluate(z)[1][:,1:],np.ones(len(J))))
  res=minimize(lambda z:z[-1],np.r_[c[1:],cap],method='SLSQP',jac=lambda z:np.r_[np.zeros(n),1.],bounds=[(0,4)]*n+[(None,None)],constraints=[{'type':'ineq','fun':con,'jac':jac}],options={'maxiter':100,'ftol':1e-10})
  c=np.r_[1,res.x[:-1]];cap,ids,w=screen(c);active[ids]=w
  print(i,len(active),cap,res.x[-1],c,flush=True)
  if cap-res.x[-1]<1e-5:break
 return [str(F(round(float(x)*10000),10000)) for x in c],cap
if __name__=='__main__':
 rx,ry,a=sys.argv[1:4];cs,v=fit(rx,ry,F(a))
 row=dict(rx=rx,ry=ry,a=a,kind='ball',coefficients=cs,screen_total=v)
 json.dump(row,open(f'pairfit_{rx}_{ry}_{a.replace("/","-")}.json','w'),indent=2);print(row,flush=True)
