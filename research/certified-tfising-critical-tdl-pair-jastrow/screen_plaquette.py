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
 X=S[:,:-1]*S[:,1:];F=X@X.T
 Fm=F-X[:,c-1,None]*X[None,:,c-1]-X[:,c,None]*X[None,:,c]
 # exterior plus plaquettes: plaquette squares with bottom-left (i,j) from -1..L-1.
 # boundary product includes whichever 1 or2 interior sites; row or interrow terms.
 b1=np.zeros((L,L),int);b2=np.zeros((L,L-1),int);b3=np.zeros((L-1,L),int)
 for i in range(-1,L):
  for j in range(-1,L):
   pts=[(a,b)for a,b in [(i,j),(i+1,j),(i,j+1),(i+1,j+1)]if 0<=a<L and 0<=b<L]
   if len(pts)==1:a,b=pts[0];b1[a,b]+=1
   elif len(pts)==2:
    (a,b),(u,v)=pts
    if a==u:b2[a,min(b,v)]+=1
    else:b3[min(a,u),b]+=1
 return S,H,V,D,Vm,Dm,Dp,Hm,P,nn,dd,F,Fm,b1,b2,b3
def ev(L,K,C,A4):
 S,H,V,D,Vm,Dm,Dp,Hm,P,nn,dd,F,Fm,b1,b2,b3=geom(L);c=L//2
 A=np.exp(K*V+C*D+A4*F);Am=np.exp(K*Vm+C*Dm+A4*Fm);Ap=np.exp(K*Vm+C*Dp+A4*Fm)
 B=np.exp(A4*(S[:,0,None]*S[None,:,0]+S[:,-1,None]*S[None,:,-1]));AW=A*B;AmW=Am*B;ApW=Ap*B
 W=np.exp(K*H);Wm=np.exp(K*Hm);plus=np.exp(K*(nn@S.T)+C*(dd@S.T)+A4*(b1@S.T+b2@(S[:,:-1]*S[:,1:]).T))
 def part(hole,wire,obs=False):
  wt=W*plus[0] if wire else W;vec=wt.copy();norm=np.log(vec.sum());vec/=vec.sum()
  for i in range(1,L):
   mat=(ApW if hole and i==c else AmW if hole and i==c+1 else AW)if wire else (Ap if hole and i==c else Am if hole and i==c+1 else A)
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
 for L in [7,9]:
  for ini in [[.17,.035,0],[.16,.03,.01]]:
   r=minimize(lambda x:ev(L,*x)[0],ini,method='Nelder-Mead',bounds=[(0,.35),(0,.2),(0,.1)],options={'maxiter':140,'xatol':1e-6})
   print(L,r.x,ev(L,*r.x),flush=True)
  print('base',L,ev(L,np.log(6/5),0,0),flush=True)
