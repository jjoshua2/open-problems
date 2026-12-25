import numpy as np
from scipy.optimize import linprog
from math import comb
from numpy.polynomial import Polynomial as P,Chebyshev as Ch
h=1/8
X0=np.array([-.987,-.902,-.753,-.582,-.191,.101,.62394,1.1422,1.871,2.245])
rho=1.6119884125
def hvec(s,d,J):
 out=np.zeros(J+1);a=np.arange(J+1)
 for e in [-1,1]:
  jj=a*e
  v=sum((-1)**k*comb(6,k)*np.maximum(0,jj+3-k-s)**(6-d)for k in range(7))
  v=np.where(jj+3<=s,0,np.where(jj-3>=s,720 if d==0 else 0,v))
  out+=v*[1/720,-1/120][d]
 out[0]/=2
 return out
for R in [1,2,3,4]:
 J=20+R; B=P.fromroots(np.repeat(X0[:7],2))
 cols=[]
 for k in range(7+R):
  q=(B*P([1,-1])**k).convert(kind=Ch).coef;c=np.zeros(J+1);c[:len(q)]=q;c[1:]/=2;cols.append(c)
 C=np.array(cols).T
 mat=np.array([np.ones(J+1)*2-np.eye(1,J+1)[0],*[hvec(s/h,d,J)for s in X0[7:]for d in (0,1)]])@C
 q0=np.linalg.solve(mat[:,:7],np.r_[1,np.zeros(6)])
 qdir=np.vstack([-np.linalg.solve(mat[:,:7],mat[:,7:]),np.eye(R)])
 q0=np.r_[q0,np.zeros(R)]
 b0=C@q0;Bdir=C@qdir
 G=np.zeros(J+1);G[:3]=np.array([66,52,2])/(120*h)
 M=h*h*(np.arange(J+1)**2)*2
 c0=G/rho+.75*rho*rho*M
 H=np.array([hvec(s,0,J) for s in np.linspace(0,J+3-.01,2000)])
 Q=np.array([u**np.arange(7+R)for u in np.linspace(0,2,1001)])
 lhs=np.r_[H@Bdir,Q@qdir];rhs=np.r_[H@b0,Q@q0]
 # reject slack around source double contacts by exclude exact tiny noise: require robust fraction baseline where positive
 scale=np.maximum(np.max(abs(lhs),axis=1),abs(rhs));keep=scale>1e-30
 rhs=rhs[keep]/scale[keep];lhs=lhs[keep]/scale[keep,None]
 rhs=np.maximum(rhs,0)
 res=linprog(c0@Bdir,A_ub=-lhs,b_ub=rhs*.999999,bounds=[(-10,10)]*R,method='highs')
 if not res.success:print(R,res.message);continue
 print(R,'cost gain',-res.fun,'free',res.x.tolist(),'min',min(rhs+lhs@res.x),flush=True)
