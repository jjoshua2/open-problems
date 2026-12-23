import numpy as np
# eta(r)=(r-c)^3*(a0+a1*r+a2*r^2), c=L/2
# eta'(0)=3c^2*a0 - c^3*a1  (since derivative: 3(r-c)^2 P+(r-c)^3 P'; at0:3c^2 a0 -c^3 a1)
# constraint eta'(0)=0 => a1=3 a0/c
for L in [4.,8.]:
 c=L/2
 for a0,a2 in [(0.01,0.001),(-0.02,0.0)]:
  a1=3*a0/c
  f=lambda r:(r-c)**3*(a0+a1*r+a2*r*r)
  fp=(f(1e-6)-f(-1e-6))/2e-6
  print(f"L={L} a0={a0} a1={a1:.6f} eta'(0)={fp:.2e} eta(0)={f(0):.5f}")
# Projection: given unconstrained (a0,a1), adjust minimally (Euclidean in coeff scaled by c) to constraint, preserving eta at r*=c/2 approx?
# Solve min ||da|| s.t. 3c^2 da0 - c^3 da1 = -eta'(0)
def project(a0,a1,L):
 c=L/2; g=np.array([3*c*c,-c**3]); rhs=-(g@np.array([a0,a1])); da=g*rhs/(g@g); return a0+da[0],a1+da[1],da
for a0,a1 in [(0.005,0.0),(-0.003,0.002)]:
 b0,b1,da=project(a0,a1,6.); print("proj",a0,a1,"->",b0,b1,"da",da)
# Toy pair cusp energy cost: relative radial trial R*exp(gamma R - R^2/(2s^2)) in 3D, kinetic+1/R expectation vs gamma, optimum near 1/4?
# numeric radial integrals l=1
r=np.linspace(1e-6,8,200000); dr=r[1]-r[0]
for s in [1.,2.]:
 vals=[]
 for gam in np.linspace(-0.5,0.75,26):
  psi=r*np.exp(gam*r-r*r/(2*s*s)); norm=np.sum(psi**2*r*r)*dr
  # E = [int r^2 (psi'^2 +2 psi^2/r^2) dr + int r^2 psi^2 (1/r) dr]/norm  (reduced mass 1/2: T=-(1)?? use units coeff 1 for comparison)
  dpsi=np.gradient(psi,dr); E=(np.sum(r*r*(dpsi**2+2*psi**2/r**2))*dr+np.sum(r*psi**2)*dr)/norm
  vals.append((E,gam))
 print("s",s,"best",min(vals),"E(gamma=0.25)",[v for v in vals if abs(v[1]-0.25)<1e-9])
