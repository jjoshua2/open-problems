
import numpy as np,json
from scipy.optimize import minimize
from numpy.polynomial import Polynomial as P,Chebyshev as C
def U(r,a):
 r=np.asarray(r);z=r/a
 return np.where(z<2,(2-z)**4*(z*z+8*z+10)/(160*np.maximum(r,1e-100)),0)
def run(R,a,rc,mu,deg=6):
 L=R/2;t0=rc/L
 z=np.linspace(0,1,301)
 t1=t0*z;t2=t0+(1-t0)*z
 ti=np.r_[t1,t2];ri=L*ti
 Bp=[P([0,1,-1])*C.basis(i,domain=[0,1]).convert(kind=P) for i in range(deg)]
 Bz=np.array([p(z) for p in Bp]).T
 D1=np.array([p.deriv()(z)/rc for p in Bp]).T
 F1=np.array([P(p.coef[1:])(z)/rc for p in Bp]).T
 D2=np.array([p.deriv()(z)/(L-rc) for p in Bp]).T
 # unknown y boundary followed by degree coefficients of left & right, λ
 B=np.zeros((2*len(z),1+2*deg));D=np.zeros_like(B);F=np.zeros_like(B)
 B[:len(z),0]=z;B[len(z):,0]=1-z
 D[:len(z),0]=1/rc;D[len(z):,0]=-1/(L-rc)
 F[:len(z),0]=1/rc;F[len(z):,0]=(1-z)/ri[len(z):]
 B[:len(z),1:1+deg]=Bz;D[:len(z),1:1+deg]=D1;F[:len(z),1:1+deg]=F1
 B[len(z):,1+deg:]=Bz;D[len(z):,1+deg:]=D2;F[len(z):,1+deg:]=Bz/ri[len(z):,None]
 b0=np.r_[1-z,np.zeros_like(z)];d0=np.r_[-np.ones_like(z)/rc,np.zeros_like(z)]
 f0=np.r_[-np.ones_like(z)/rc,-1/ri[len(z):]]
 h0=ri/a;v=(1.2-h0*h0/2+3*h0**3/16-h0**5/160)/a
 spec=U(R-ri,a)+U(R+ri,a);tilt=mu*np.r_[np.zeros_like(z),np.ones_like(z)]
 def g(x): return (d0+D@x[:-1])/2+f0+F@x[:-1]-(b0+B@x[:-1])**2/2+v-spec-tilt-x[-1]
 def jac(x): return np.c_[D/2+F-(b0+B@x[:-1])[:,None]*B,-np.ones(len(ti))]
 x0=np.r_[.5,np.zeros(2*deg),-1.]
 zopt=minimize(lambda x:-x[-1],x0,jac=lambda x:np.r_[np.zeros(len(x)-1),-1.],method='SLSQP',constraints=[dict(type='ineq',fun=g,jac=jac)],options={'maxiter':200,'ftol':1e-10})
 x=zopt.x;left=P([1,x[0]-1])+sum(c*p for c,p in zip(x[1:1+deg],Bp));right=P([x[0],-x[0]])+sum(c*p for c,p in zip(x[1+deg:-1],Bp))
 lam=min(x[-1]+min(g(x)), -2*(U(L,a)+U(R,a))-mu)
 # per-site no nuclear residual (safe approx screen), compare actual N10
 delta=-.5-lam+1.2/a-(9/10)*U(R,a)
 cap=delta/min(mu,U(2*rc,a)/2)
 allcap=delta/min(mu,U(2*rc,a))
 return dict(R=R,a=a,rc=rc,mu=mu,lam=lam,raw_floor=lam-1.2/a,defect_cap=cap,any_cap_per_n=allcap,left=left.coef.tolist(),right=right.coef.tolist(),success=bool(zopt.success))

out=[]
for R,aa,rcs in [(10,[5,5.5,6,6.5,7],[1.25,1.5,1.75,2,2.25]),(15,[7.5,8,8.5,9,9.5,10],[2.5,2.75,3,3.25,3.5])]:
 for a in aa:
  for rc in rcs:
   for fac in [.5,1]:
    mu=float(U(2*rc,a)*fac)
    q=run(R,a,rc,mu)
    q['fac']=fac;out.append(q)
print(json.dumps(out))
