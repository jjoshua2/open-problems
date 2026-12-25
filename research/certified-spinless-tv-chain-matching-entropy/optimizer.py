import numpy as np,itertools,json
from fractions import Fraction as F
N=8;lat=[sum(1<<i for i in s) for s in itertools.combinations(range(N),N//2)];idx={b:i for i,b in enumerate(lat)}
L=np.zeros((len(lat),len(lat)),dtype=np.int64);I=np.zeros(len(lat),dtype=np.int64)
l=np.array([b&1 for b in lat]);r=np.array([(b>>(N-1))&1 for b in lat])
for k,b in enumerate(lat):
 for i in range(N-1):
  x,y=(b>>i)&1,(b>>(i+1))&1
  I[k]+=x*y
  if x!=y:L[idx[b^(3<<i)],k]+=1
assert np.array_equal(L,L.T)
def energy(v,V):
 norm=sum(x*x for x in v);hop=sum(v[i]*v[j]*int(L[i,j]) for i,j in zip(*np.nonzero(L)));occ=sum(x*x*int(I[i]) for i,x in enumerate(v));a=sum(x*x*int(l[i]) for i,x in enumerate(v));b=sum(x*x*int(r[i]) for i,x in enumerate(v))
 E=(F(-hop+V*occ,norm)+V*F(a*b,norm*norm))/N
 return E,dict(norm=norm,K=str(F(-hop,norm*N)),I=str((F(occ,norm)+F(a*b,norm*norm))/N),nL=str(F(a,norm)),nR=str(F(b,norm)))
rows=[]
for V in (1,2,4):
 best=None
 for s,t in ((.1,.9),(.9,.1),(.5,.5),(.05,.95)):
  for k in range(80):
   w,z=np.linalg.eigh(-L+np.diag(V*(I+t*l+s*r)))
   u=z[:,0];v=[int(round(x*10**6)) for x in u]
   E,d=energy(v,V)
   if best is None or E<best[0]:best=(E,v,d)
   s,t=.5*s+.5*np.sum(l*u*u),.5*t+.5*np.sum(r*u*u)
 E,v,d=best;rows.append(dict(V=V,upper=str(E),vector=v,**d))
print(json.dumps(rows,separators=(',',':')))
