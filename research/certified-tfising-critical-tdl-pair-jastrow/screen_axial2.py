import numpy as np
from scipy.optimize import minimize
from functools import lru_cache
h=3.04438
@lru_cache(None)
def geom(L):
 S=(1-2*((np.arange(1<<L)[:,None]>>np.arange(L))&1)).astype(np.int16);c=L//2
 H=(S[:,:-1]*S[:,1:]).sum(1);V=S@S.T;D=S[:,:-1]@S[:,1:].T+S[:,1:]@S[:,:-1].T
 Vm=V-S[:,c,None]*S[None,:,c]
 Dm=D-S[:,c,None]*(S[None,:,c-1]+S[None,:,c+1]);Dp=D-(S[:,c-1,None]+S[:,c+1,None])*S[None,:,c]
 Hm=H-S[:,c]*(S[:,c-1]+S[:,c+1]);P=S[:,c]*S[:,c+1]
 H2=(S[:,:-2]*S[:,2:]).sum(1);H2m=H2-S[:,c]*(S[:,c-2]+S[:,c+2])
 nn=np.zeros((L,L),int);dd=nn.copy();aa=nn.copy()
 for i in range(L):
  for j in range(L):
   nn[i,j]=sum(not(0<=i+di<L and 0<=j+dj<L)for di,dj in [(0,1),(0,-1),(1,0),(-1,0)])
   dd[i,j]=sum(not(0<=i+di<L and 0<=j+dj<L)for di,dj in [(1,1),(1,-1),(-1,1),(-1,-1)])
   aa[i,j]=sum(not(0<=i+di<L and 0<=j+dj<L)for di,dj in [(2,0),(-2,0),(0,2),(0,-2)])
 return S,H,V,D,Vm,Dm,Dp,Hm,P,H2,H2m,nn,dd,aa
def ev(L,K,C,B2):
 S,H,V,D,Vm,Dm,Dp,Hm,P,H2,H2m,nn,dd,aa=geom(L);c=L//2
 A=np.exp(K*V+C*D);Am=np.exp(K*Vm+C*Dm);Ap=np.exp(K*Vm+C*Dp)
 B=np.exp(B2*V);Bm=np.exp(B2*Vm)
 W=np.exp(K*H+B2*H2);Wm=np.exp(K*Hm+B2*H2m);plus=np.exp(K*(nn@S.T)+C*(dd@S.T)+B2*(aa@S.T))
 def part(hole,wire,obs=False):
  w0=W*plus[0]if wire else W;w1=W*plus[1]if wire else W
  v=w0[:,None]*A*w1[None,:];norm=np.log(v.sum());v/=v.sum()
  for i in range(2,L):
   mat=Ap if hole and i==c else Am if hole and i==c+1 else A
   mat2=Bm if hole and i in (c,c+2)else B
   v=v.T@mat2;v*=mat;v*=Wm if hole and i==c else W
   if wire:v*=plus[i]
   if obs and i==c:v*=P
   a=max(abs(v).sum(),1e-300)if obs and i>=c else v.sum()
   norm+=np.log(a);v/=a
  return norm+np.log(v.sum())
 z=part(False,False);zz=np.exp(part(False,False,True)-z);xx=np.exp(part(True,True)-part(False,True))
 return -2*zz-h*xx,zz,xx
if __name__=='__main__':
 for L in [5,7,9]:
  for ini in [[.17,.035,0],[.16,.025,.015]]:
   opt=minimize(lambda x:ev(L,*x)[0],ini,method='Nelder-Mead',bounds=[(0,.35),(0,.2),(0,.1)],options={'maxiter':120,'xatol':1e-5})
   print(L,opt.x,ev(L,*opt.x),flush=True)
