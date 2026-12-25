import numpy as np,math
from scipy.integrate import cumulative_trapezoid
from itertools import product
for d in [2,3]:
 C=1.106103066708 if d==2 else .898334428208
 t=np.linspace(0,4,401)
 p3=lambda x:np.where(x<=2,1-3*x/8,np.where(x<=4,(4-x)**2/(8*np.maximum(x,1e-12)),0))
 p3v=p3(t)
 if d==2:
  ss=np.linspace(0,4,1001)
  p=np.trapz(p3(np.sqrt(t[:,None]**2+ss[None,:]**2)),ss,axis=1)/(2*np.log(2))
 else:p=p3v
 tc=np.linspace(0,2,31)
 T=np.stack(np.meshgrid(*([tc]*d),indexing='ij'),-1)
 P=np.prod(np.where(T<=1,1-1.5*T*T+.75*T**3,.25*(2-T)**3),axis=-1)
 Q=np.sqrt(np.sum(T*T,axis=-1))
 u=np.linspace(0,3,1001);mass=cumulative_trapezoid(np.sinc(u/np.pi)**4,u,initial=0)*3/np.pi
 def den(q):return np.maximum(.17753,2/np.maximum(q,1e-30)-C) if d==2 else 3/np.maximum(q,1e-30)**2-2*C
 for R in [4,5,6,8,10,15,20,30,50,100]:
  choices=[]
  for b in np.arange(.01,.476 if d==2 else .322,.005):
   if b*R>=3:continue
   inf=(2*np.log(2) if d==2 else 3*np.pi/4)/(b*R)**d/np.sinc(b*R/np.pi)**4
   D=den(t*b)
   if D.min()<=0:continue
   gamma=2*np.max(p*p/D)
   choices.append((inf,gamma,'radial',b,0))
  for b in ([.25,.30,.33]if d==2 else [.12,.15,.17]):
   for s in np.arange(1,25,.5):
    m=np.interp(min(3,s*b/math.sqrt(d)),u,mass)**d
    inf=(1+s/R)**d/m
    q=2*b*Q;D=den(q)
    if D.min()<=0:continue
    B=np.minimum(1,(4/np.pi if d==2 else 1.5)/(np.maximum(q,1e-30)*(R+s)))
    gamma=2*np.max((P*B)**2/D)
    choices.append((inf,gamma,'conv',b,s))
  print('d',d,'R',R,end=' ')
  for k in [2,3,4,5]:
   V=[(.2*g/(.2*g+(k/inf-1)**2),inf,g,m,b,s)for inf,g,m,b,s in choices if inf<k]
   print(k,tuple(round(x,5)if isinstance(x,(float,np.floating))else x for x in min(V))if V else None,end='; ')
  print()
