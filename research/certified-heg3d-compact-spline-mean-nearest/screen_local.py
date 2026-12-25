import numpy as np
from scipy.optimize import minimize
from math import comb
from numpy.polynomial import Polynomial as P,Chebyshev as Ch
from itertools import product
h=1/8
X0=np.array([-.987,-.902,-.753,-.582,-.191,.101,.62394,1.1422,1.871,2.245])
J=np.arange(-20,21); mult=np.where(J==0,1,2)
def hvec(s,d=0):
 a=np.arange(21)
 # use symmetry and support, prevent cancellation on distant j via known exact H basis integral for j>=s+3.
 out=np.zeros(21)
 for e in [-1,1]:
  jj=a*e
  v=sum((-1)**k*comb(6,k)*np.maximum(0,jj+3-k-s)**(6-d) for k in range(7))
  v=np.where(jj+3<=s,0,np.where(jj-3>=s,720 if d==0 else 0,v))
  out+=v*[1/720,-1/120][d]
 out[0]/=2
 return out
G=np.zeros(21);G[:3]=np.array([66,52,2])/(120*h)
M=h*h*(np.arange(21)**2)*2
def calc(x):
 B=P.fromroots(np.repeat(x[:7],2))
 cols=[]
 for k in range(7):
  q=(B*P([1,-1])**k).convert(kind=Ch).coef
  c=np.zeros(21);c[:len(q)]=q;c[1:]/=2;cols.append(c)
 C=np.array(cols).T
 mat=np.array([np.ones(21)*2-np.eye(1,21)[0],*[hvec(s/h,d)for s in x[7:]for d in (0,1)]])@C
 try:q=np.linalg.solve(mat,np.r_[1,np.zeros(6)])
 except np.linalg.LinAlgError:return None
 b=C@q
 g=G@b;m=h*h/2+M@b
 if g<=0 or m<=0:return None
 rho=(g/(1.5*m))**(1/3);cost=g/rho+.75*rho*rho*m
 return b,q,rho,cost
base=calc(X0);print('baseline',base[2:],base[1],flush=True)
def obj(x):
 a=calc(x)
 if a is None: return 100
 return a[3]

from scipy.optimize import minimize
cstar=.895929255149
for z in [1.25,1.5,1.55]:
 def obj(y):
  x=y[:10];rr=y[10];a=calc(x)
  if a is None:return 1000
  b,q,_,_=a
  g=G@b;m=h*h/2+M@b
  val=2*hvec(z/(rr*h))@b/z
  if val<=0 or z>=rr*x[7]:return 1000
  cost=g/rr+.75*rr*rr*m
  if cost<cstar:return 1000
  return 2*(cost-cstar)/val
 bounds=[(v-.035,v+.035)for v in X0[:7]]+[(v-.15,v+.15)for v in X0[7:]]+[(1.5,1.8)]
 y=np.r_[X0,1.64]
 r=minimize(obj,y,method='Nelder-Mead',bounds=bounds,options={'maxiter':1800,'xatol':1e-7,'fatol':1e-10})
 print(z,r.fun,r.nit,r.x.tolist(),flush=True)
