from itertools import product
import numpy as np
from scipy.linalg import eigh
def run(pts,root,hs,Ts):
 n=len(pts);d=1<<n
 E=[(i,j)for i in range(n)for j in range(i+1,n)if sum(abs(pts[i][a]-pts[j][a])for a in (0,1))==1]
 de=np.zeros(n)
 for i,j in E:de[i]+=1;de[j]+=1
 de=4-de
 z=np.array([[1-2*(t>>i&1)for i in range(n)]for t in range(d)])
 D=np.diag(sum(z[:,i]*z[:,j]for i,j in E));X=np.zeros((d,d))
 for t in range(d):
  for i in range(n):X[t,t^(1<<i)]=1
 for h in hs:
  e,V=eigh(D+h*X);e-=e[-1]
  Z=(V.T*z[:,root])@V; W=(V.T*(z@de))@V
  out=[]
  for T in Ts:
   w=np.exp(e/T); da=e[:,None]-e[None,:];dw=w[:,None]-w[None,:]
   with np.errstate(divide='ignore',invalid='ignore'):g=np.where(np.abs(da)>1e-10,dw/da,(w[:,None]+w[None,:])/(2*T))
   out.append(np.sum(g*Z*W)/sum(w))
  print(n,h,[(T,round(v,5))for T,v in zip(Ts,out)],flush=True)
hs=[2,2.5,3,3.04438,3.05,3.29,3.5,4]
Ts=[.5,1,1.5,2,2.5,3,3.5,4]
run(list(product(range(2),range(3))),1,hs,Ts)
run([(0,0),(1,0),(-1,0),(0,1),(0,-1)],0,hs,Ts)
run(list(product(range(3),range(3))),4,hs,Ts)
