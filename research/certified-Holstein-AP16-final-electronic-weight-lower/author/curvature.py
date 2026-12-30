"""Exact prospective local interpolation allowance; no wavefunction, no score."""
from fractions import Fraction as F
import json
from pathlib import Path
K=range(-8,9);H=F(1,8);G=F(1,32)
def exact(*xs):
 for x in xs:
  if isinstance(x,(list,tuple)):exact(*x)
  else:assert type(x) in (int,F), (type(x),x)
def prod(a,b):
 exact(a,b)
 vals=[x*y for x in a for y in b];return min(vals),max(vals)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def scale(a,s):return min(s*a[0],s*a[1]),max(s*a[0],s*a[1])
def clip(a,b):
 r=max(a[0],b[0]),min(a[1],b[1]);assert r[0]<=r[1];return r
def sq(a):
 lo,hi=a;v=[lo*lo,hi*hi];return (F(0) if lo<=0<=hi else min(v),max(v))
def h(x):return x*x-x**4/2
def d(x):return 2*x*(1-x)*(1-x*x)
def d2(x):return -4-12*x+24*x*x
def bounds(k):
 a=(F(k,8),F(k+1,8));lo,hi=a
 ax=sq(a);h0=(ax[0]-ax[0]**2/2,ax[1]-ax[1]**2/2)
 d0=clip(scale(prod(prod(a,(1-hi,1-lo)),(1-ax[1],1-ax[0])),2),(F(-8,5),F(1,2)))
 h2=(2-6*ax[1],2-6*ax[0]);dv=[d2(lo),d2(hi)]
 if lo<=F(1,4)<=hi:dv.append(d2(F(1,4)))
 d20=(min(dv),max(dv))
 exact(h0,d0,h2,d20)
 return h0,d0,h2,d20
def curv(k,l):
 h0,d0,h2,d20=bounds(k);j0,e0,j2,e20=bounds(l)
 ux=add(prod(d20,j0),prod(h2,e0))[1]
 uy=add(prod(e20,h0),prod(j2,d0))[1]
 kx,ky=G*max(0,ux),G*max(0,uy)
 assert 0<=kx<=F(7,10) and 0<=ky<=F(7,10)
 c=H*H*(kx+ky)/8
 exact(kx,ky,c)
 return kx,ky,c
cells={(k,l):curv(k,l) for k in range(-8,8) for l in range(-8,8)}
vs={(k,l):max(cells[a,b][2] for a in (k-1,k) for b in (l-1,l) if (a,b) in cells) for k in K for l in K}
assert all(all(vs[k+i,l+j]>=c for i in (0,1) for j in (0,1)) for (k,l),(_,_,c) in cells.items())
assert max(vs.values())*16<=F(7,160)
exact(*cells.values(),*vs.values())
assert cells[-1,4][2]==F(583,16777216)
out=dict(cell={f'{k},{l}':[str(x) for x in v] for (k,l),v in cells.items()},vertex={f'{k},{l}':str(v) for (k,l),v in vs.items()},global_max_bound='7/160')
Path('curvature.json').write_text(json.dumps(out,indent=2)+'\n')
