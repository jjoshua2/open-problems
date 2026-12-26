import numpy as np
from itertools import product
from scipy.linalg import eigh
p=list(product(range(2),range(3))); n=6; d=64
z=np.array([[1-2*(t>>i&1)for i in range(n)]for t in range(d)])
E=[(i,j)for i in range(n)for j in range(i+1,n)if sum(abs(p[i][a]-p[j][a])for a in (0,1))==1]
D=np.diag(sum(z[:,i]*z[:,j]for i,j in E)); X=np.zeros((d,d));
for t in range(d):
 for i in range(n):X[t,t^(1<<i)]=1
for h,T,b in product([2,3,3.5,4],[.5,1,2,3,4,5,6],[.25,.5,1,2,4]):
 e,V=eigh(D+h*X+b*np.diag(z.sum(1)));w=np.exp((e-e[-1])/T);m=(V**2@w)@z/w.sum();lo=max(m);up=(b+2)/np.hypot(h,b+2)*np.tanh(np.hypot(h,b+2)/T)
 if lo>up+1e-5:print('center>corner',h,T,b,lo,up)
