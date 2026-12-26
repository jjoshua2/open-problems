import numpy as np
from scipy.optimize import minimize
from functools import lru_cache
h=3.04438
@lru_cache(None)
def geom(L):
 S=1-2*((np.arange(1<<L)[:,None]>>np.arange(L))&1);S=S.astype(np.int16);c=L//2
 H=(S[:,:-1]*S[:,1:]).sum(1);V=S@S.T;D=S[:,:-1]@S[:,1:].T+S[:,1:]@S[:,:-1].T
 # cross matrices remove terms with central hole in lower or upper row.
 Vm=V-S[:,c,None]*S[None,:,c]
 Dm=D-S[:,c,None]*(S[None,:,c-1]+S[None,:,c+1]);Dp=D-(S[:,c-1,None]+S[:,c+1,None])*S[None,:,c]
 Hm=H-S[:,c]*(S[:,c-1]+S[:,c+1]);P=S[:,c]*S[:,c+1]
 nn=np.zeros((L,L),int);dd=nn.copy()
 for i in range(L):
  for j in range(L):
   nn[i,j]=sum(not(0<=i+di<L and 0<=j+dj<L)for di,dj in [(0,1),(0,-1),(1,0),(-1,0)])
   dd[i,j]=sum(not(0<=i+di<L and 0<=j+dj<L)for di,dj in [(1,1),(1,-1),(-1,1),(-1,-1)])
 return S,H,V,D,Vm,Dm,Dp,Hm,P,nn,dd
def ev(L,K,C):
 S,H,V,D,Vm,Dm,Dp,Hm,P,nn,dd=geom(L);c=L//2
 A=np.exp(K*V+C*D);Am=np.exp(K*Vm+C*Dm);Ap=np.exp(K*Vm+C*Dp)
 W=np.exp(K*H);Wm=np.exp(K*Hm);plus=np.exp(K*(nn@S.T)+C*(dd@S.T))
 def part(hole,wire,obs=False):
  wt=W*plus[0] if wire else W;vec=wt.copy();norm=np.log(vec.sum());vec/=vec.sum()
  for i in range(1,L):
   mat=Ap if hole and i==c else Am if hole and i==c+1 else A
   vec=vec@mat;vec*=Wm if hole and i==c else W
   if wire:vec*=plus[i]
   if obs and i==c:vec*=P
   if obs and i>=c:
    a=max(abs(vec).sum(),1e-300)
   else:a=vec.sum()
   norm+=np.log(a);vec/=a
  return norm+np.log(vec.sum())
 Z=part(False,False);zz=np.exp(part(False,False,True)-Z)
 xx=np.exp(part(True,True)-part(False,True))
 return -2*zz-h*xx,zz,xx
if __name__=='__main__':
 for L in [5,7,9,11]:
  for ini in [[.18,.0],[.16,.03],[.14,.06]]:
   r=minimize(lambda x:ev(L,*x)[0],ini,method='Nelder-Mead',bounds=[(0,.35),(0,.2)],options={'maxiter':140,'xatol':1e-6})
   print(L,r.x,ev(L,*r.x),flush=True)
  print('base',L,ev(L,np.log(6/5),0),flush=True)
