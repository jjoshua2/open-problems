# SPDX-License-Identifier: Apache-2.0
"""Coulomb shear instability of 26-site Bravais lattices in a square torus."""
import numpy as np
from scipy.special import erfc
from scipy.optimize import minimize
from itertools import product
import json
N=26
L=50*np.sqrt(np.pi*N)
I,J=np.triu_indices(N,1)
def ewald(alpha=3.5,M=2,K=7):
 a=alpha
 R=np.array(list(product(range(-M,M+1),repeat=2)),float)
 r=np.linalg.norm(R,axis=1)
 const=N/2*np.sum(erfc(a*r[r>0])/r[r>0])-N*a/np.sqrt(np.pi)-N*N*np.sqrt(np.pi)/a
 g=2*np.pi*np.array([(x,y) for x,y in product(range(-K,K+1),repeat=2) if x>0 or (x==0 and y>0)])
 k=np.linalg.norm(g,axis=1)
 W=2*np.pi*erfc(k/(2*a))/k
 g,W=g[W>1e-15],W[W>1e-15]
 def calc(x,hess=False):
  x=x.reshape(-1,2)
  d=x[I]-x[J]
  d-=np.rint(d)
  z=d[:,None,:]+R
  r=np.sqrt(np.einsum('ija,ija->ij',z,z))
  V=erfc(a*r)/r
  t=2*a/np.sqrt(np.pi)*np.exp(-(a*r)**2)
  dr=-(V+t)/r**2
  ph=x@g.T
  c=np.cos(ph);s=np.sin(ph)
  co=c.sum(0);si=s.sum(0)
  E=const+V.sum()+W@(co**2+si**2)
  gr=np.einsum('ija,ij->ia',z,dr)
  grad=2*((c*si-s*co)*W)@g
  np.add.at(grad,I,gr)
  np.add.at(grad,J,-gr)
  if not hess:return E,grad.ravel()
  local=np.einsum('ija,ijb,ij->iab',z,z,(2*a*a*t-3*dr)/r**2)+dr.sum(1)[:,None,None]*np.eye(2)
  reciprocal=-2*np.einsum('ig,ga,gb->iab',np.cos(d@g.T)*W,g,g)
  pair=local+reciprocal
  H=np.zeros((N,N,2,2))
  H[I,J]=H[J,I]=-pair
  H[np.arange(N),np.arange(N)]=-H.sum(1)
  return E,grad.ravel(),H.transpose(0,2,1,3).reshape(52,52)
 return calc
calc=ewald()
def bravais():
 for a in range(1,N+1):
  if N%a:continue
  c=N//a
  for b in range(a):
   A=np.array([[a,0],[b,c]])
   x=np.array(list(product(range(a),range(c))))@np.linalg.inv(A).T%1
   yield (a,b,c),x
def families(x):
 g=np.array([(i,j) for i,j in product(range(-8,9),repeat=2) if i>0 or (i==0 and j>0)])
 s=abs(np.exp(2j*np.pi*(x@g.T)).sum(0))**2/26
 return [(g[j].tolist(),round(s[j],2)) for j in s.argsort()[::-1][:5]]

# Coordinates here are in units of L. The Ewald energy returned by calc
# is in units of 1/L. All displayed energies below are Ha per particle.
if __name__=="__main__":
 tests=[]
 for key,lattice in bravais():
  en,g,H=calc(lattice,True)
  assert np.linalg.norm(g)<1e-7
  tests.append((en,key,np.linalg.eigvalsh(H)[0]))
 assert len(tests)==42 and max(t[2] for t in tests)<0
 # Choose a representative of the lowest simple lattice's symmetry orbit.
 x=next(x for key,x in bravais() if key==(13,5,2))
 E,g,H=calc(x,True)
 assert abs(E-min(t[0] for t in tests))<1e-9
 w,v=np.linalg.eigh(H)
 q=np.array([2,1])
 theta=2*np.pi*x@q
 M=v[:,0].reshape(26,2)
 amp=np.linalg.eigh(M.T@M)[1][:,1]
 if amp[1]<0: amp=-amp
 for fn in [np.sin,np.cos]:
  mode=(fn(theta)[:,None]*amp).ravel()
  assert np.linalg.norm(H@mode-w[0]*mode)<1e-7
 direction=np.cos(theta)[:,None]*amp
 res=minimize(calc,(x+.006*direction).ravel(),jac=True,method='L-BFGS-B',
              options={'ftol':1e-15,'gtol':1e-9,'maxiter':500})
 X=res.x.reshape(N,2)
 lam=np.linalg.eigvalsh(calc(X,True)[2])
 assert res.success and lam[2]>0 and max(abs(lam[:2]))<1e-7
 # Repeat with a different Ewald splitting and larger sums.
 alt=ewald(4.5,3,12)
 assert abs(alt(X)[0]-res.fun)<1e-8
 for key,lattice in bravais():
  assert np.linalg.eigvalsh(alt(lattice,True)[2])[0]<0
 rows=[]
 def add(k,coords,val):
  rows.append(dict(k=k,energy=val/N/L,gain=(E-val)/N/L*1e6,
                   percent=100*(E-val)/(E-res.fun),xy=coords.tolist()))
 add(0,x,E)
 for k in range(1,7):
  F=np.stack([fn(theta*i) for i in range(1,k+1) for fn in [np.cos,np.sin]],axis=1)
  def model(y):
   val,grad=calc(x+F@y.reshape(-1,2))
   return val,(F.T@grad.reshape(-1,2)).ravel()
  init=np.zeros((2*k,2))
  init[0]=.01*amp
  out=minimize(model,init.ravel(),jac=True,method='L-BFGS-B',
               options={'ftol':1e-15,'gtol':1e-10,'maxiter':500})
  assert out.success
  add(k,x+F@out.x.reshape(-1,2),out.fun)
 add(7,X,res.fun)
 print(json.dumps(dict(rows=rows,eigenvalues=w[:6].tolist(),soft=lam[:5].tolist(),
                      frequency_ratio=np.sqrt(lam[3]/lam[2]),polarization=amp.tolist(),
                      transverse_fraction=1-(q@amp)**2/(q@q),simple_lattices=len(tests))))

