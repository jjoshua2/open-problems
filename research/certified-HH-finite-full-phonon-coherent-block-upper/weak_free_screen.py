import numpy as np
from scipy.optimize import minimize
p=np.pi
for m in [0,1,2,3,5,10,20,40,80]:
 x=np.arange(-m,m+1);C=lambda j: .5 if j==0 else (-2/(p*j)**2 if j%2 else 0)
 A=np.array([[C(i-j) for j in x]for i in x]);c=np.array([C(i) for i in x])
 K=-4/p
 def fun(a):
    a0=np.r_[0,a,0];v=np.diff(a0);return K*np.exp(-.5*v@v)+.2/4-.04+.25*a@A@a-.2*c@a
 a0=np.zeros(2*m+1);a0[m]=.04
 z=minimize(fun,a0,method='BFGS',tol=1e-10)
 print(m,z.fun,z.x[m:m+min(8,m+1)],z.success)
