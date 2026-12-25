import numpy as np
from scipy.optimize import minimize
L=8;C=np.cos(2*np.pi*np.arange(L)/L)
K=[(i,j)for i in range(L)for j in range(L)if (i,j)<((i+L//2)%L,(j+L//2)%L)]
eps=[];kx=[]
for i,j in K:
 e=-2*(C[i]+C[j])
 if e>1e-9:i=(i+4)%L;j=(j+4)%L;e=-e
 eps.append(-abs(e));kx.append(C[i])
eps=np.array(eps);kx=np.array(kx);vals=sorted(set(round(abs(x),10)for x in eps if abs(x)>1e-9));idx=np.array([vals.index(round(abs(x),10)) if abs(x)>1e-9 else -1 for x in eps]);print('classes',vals,'count',[(x,int(sum(idx==i)))for i,x in enumerate(vals)])
for V in [1,2,4]:
 def E(r,ret=False):
  a=(1-r*r)/(1+r*r);b=2*r/(1+r*r);c=np.where(idx<0,0,(a*a-b*b)[idx]);s=np.where(idx<0,1,(2*a*b)[idx]);m=s.sum()/64;K=eps@c/64;g=-K/4
  e=K+2*V*(.25-m*m-g*g)
  return (e,m,g,K) if ret else e
 r=minimize(E,np.full(len(vals),.2),bounds=[(0,np.sqrt(2)-1)]*len(vals),method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-10})
 print(V,r.x,E(r.x,True),flush=True)
