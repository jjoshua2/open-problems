
import numpy as np,json
from numpy.polynomial import Polynomial as P,Chebyshev as C
from scipy.optimize import minimize
t=np.r_[np.linspace(0,1,501),np.linspace(0,.05,101)]
def run(R,a,deg=10):
 L=R/2;r=L*t
 def U(r):
  z=r/a
  return np.where(z<2,(2-z)**4*(z*z+8*z+10)/(160*np.maximum(r,1e-100)),0)
 b=[P([0,1,-1])*C.basis(i,domain=[0,1]).convert(kind=P) for i in range(deg)]
 base=P([1,0,-1]);B=np.array([z(t) for z in b]).T;D=np.array([z.deriv()(t)/L for z in b]).T;F=np.array([P(z.coef[1:])(t)/L for z in b]).T
 ex=U(R-r)+U(R+r);z=r/a
 vv=(1.2-z*z/2+3*z**3/16-z**5/160)/a
 b0=base(t);d0=base.deriv()(t)/L;f0=P(base.coef[1:])(t)/L
 def loc(x):return (d0+D@x)/2+f0+F@x-(b0+B@x)**2/2+vv-ex
 out=minimize(lambda x:-x[-1],np.r_[np.zeros(deg),-1.],method='SLSQP',constraints=[dict(type='ineq',fun=lambda x:loc(x[:-1])-x[-1])],options={'maxiter':200,'ftol':1e-11})
 w=base+sum(c*p for c,p in zip(out.x[:-1],b));lam=min(min(loc(out.x[:-1])),-2*(U(L)+U(R)))
 return dict(R=R,a=a,lam=lam,raw=lam-1.2/a,coeff=w.coef.tolist(),success=bool(out.success))
results=[]
for R in [8,9,11,12,13,14,16,17]:
 for a in ([.55*R,.58*R,.6*R]):
  q=run(R,a);results.append(q)
print(json.dumps(results))
