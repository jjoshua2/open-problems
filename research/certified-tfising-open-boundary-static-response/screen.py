import numpy as np,itertools,math
from scipy.linalg import eigh
pts=list(itertools.product(range(2),range(3)));n=len(pts);d=1<<n
E=[(i,j)for i,p in enumerate(pts)for j,q in enumerate(pts)if i<j and abs(p[0]-q[0])+abs(p[1]-q[1])==1]
def Cmat(h,T):
 z=np.array([[1-2*(t>>i&1)for i in range(n)]for t in range(d)],float)
 H=np.diag(-sum(z[:,i]*z[:,j]for i,j in E))
 for t in range(d):
  for i in range(n):H[t,t^(1<<i)]=-h
 e,U=eigh(H);p=np.exp(-(e-e[0])/T);p/=p.sum()
 de=e[None,:]-e[:,None];dp=p[:,None]-p[None,:]
 with np.errstate(invalid='ignore',divide='ignore'):W=np.where(np.abs(de)<1e-9,p[:,None]/T,dp/de)
 V=np.array([U.T@(z[:,i,None]*U)for i in range(n)])
 return np.einsum('iab,jab,ab->ij',V,V,W,optimize=True)
def lb(L,origin,C):
 best={}
 for swap,sx,sy,j in itertools.product([0,1],[-1,1],[-1,1],range(n)):
  def off(p):x,y=p;return (sx*(y if swap else x),sy*(x if swap else y))
  jx,jy=off(pts[j]);embed=[(origin[0]+off(p)[0]-jx,origin[1]+off(p)[1]-jy)for p in pts]
  if any(not(0<=x<L and 0<=y<L)for x,y in embed):continue
  for i,p in enumerate(embed):best[p]=max(best.get(p,0),C[i,j])
 return sum(best.values()),len(best)
def ub(L,origin,T):
 from collections import defaultdict
 t=math.tanh(1/T)
 def ne(p):
  x,y=p;return [(a,b)for a,b in [(x+1,y),(x-1,y),(x,y+1),(x,y-1)]if 0<=a<L and 0<=b<L]
 D={(origin,j):1 for j in ne(origin)};z=1
 for k in range(1,65):
  u=sum(D.values());z+=u*t**k
  if k==64:break
  E=defaultdict(int)
  for (i,j),c in D.items():
   for q in ne(j):
    if q!=i:E[j,q]+=c
  D=E
 return (z+u*t**64*3*t/(1-3*t))/T
L=11
for h,T in itertools.product([2,3,3.5,4],[4,5,6]):
 C=Cmat(h,T)
 c,e,o=(L//2,L//2),(0,L//2),(0,0)
 lc,le,lo=[lb(L,p,C)[0]for p in [c,e,o]]
 ue,uo=[ub(L,p,T)for p in [e,o]]
 print(h,T,round(lc,6),round(le,6),round(uo,6),round(ue,6),'C>O',lc>uo,'E>O',le>uo,'C>E',lc>ue)
