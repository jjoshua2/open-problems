"""Exploratory optimization only. The witness verifier does not import this file."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import minimize
import json
n=128
r=np.arange(1,n+1)/n
u=np.maximum(r[:,None],r[None,:]);v=np.minimum(r[:,None],r[None,:])
A=1/u;B=u+v*v/(3*u)
def fun(w):
    a=w@A@w;b=w@B@w
    return a*b,2*(A@w*b+B@w*a)
w0=np.diff(np.r_[0,r**2.7558])
o=minimize(fun,w0,jac=True,method='SLSQP',bounds=[(0,1)]*n,constraints={'type':'eq','fun':lambda w:sum(w)-1,'jac':lambda w:np.ones(n)},options={'ftol':1e-13,'maxiter':500})
assert o.success
den=10**10;w=np.rint(o.x*den).astype(np.int64);w[np.argmax(w)]+=den-int(w.sum());assert w.min()>=0 and w.sum()==den
json.dump({'radius_den':n,'radius_num':list(range(1,n+1)),'mass_den':den,'mass_num':[int(x) for x in w]},open('witness.json','w'),indent=2)
print('exploratory coefficient',np.sqrt(o.fun),'iterations',o.nit)
