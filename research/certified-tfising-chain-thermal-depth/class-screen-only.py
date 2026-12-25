import numpy as np
from scipy.optimize import minimize
from itertools import product
def H(n,h):
 dim=1<<n;A=np.zeros((dim,dim));z0=np.zeros(dim);z1=np.zeros(dim)
 for s in range(dim):
  z=[1-2*((s>>i)&1)for i in range(n)]
  z0[s]=z[0];z1[s]=z[-1];A[s,s]=-sum(z[i]*z[i+1]for i in range(n-1))
  for i in range(n):A[s,s^(1<<i)]-=h
 return A,z0,z1
for h in (.5,1,2):
 print("h",h)
 for k in range(1,7):
  A,l,r=H(k,h)
  def f(v):
   a,b=v;return (np.linalg.eigvalsh(A-np.diag(a*l+b*r))[0]+(a*a+b*b)/2)/k
  best=min([minimize(f,x,bounds=[(-1,1)]*2,method='Nelder-Mead')for x in ([0,0],[.5,.5],[1,1],[1,-1],[-.3,.7])],key=lambda a:a.fun)
  print(k,best.fun,best.x)
