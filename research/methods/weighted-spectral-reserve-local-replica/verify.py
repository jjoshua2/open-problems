"""Exact standalone controls: weighted classical reserve + replica identity.
Synthetic Lieb example is not an official benchmark or a new depth row.
Python stdlib, no floating point solver."""
from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
import json

# Synthetic Lieb cells: A=(x,y,0), horizontal and vertical inserted B,C.
# A-B links fractions of neighboring cells. Unit J, 4x4 torus.
def lieb(L):
 V=list(product(range(L),range(L),range(3)));E=set()
 for x,y in product(range(L),repeat=2):
  for u in [(x,y,1),((x-1)%L,y,1),(x,y,2),(x,(y-1)%L,2)]:
   E.add(tuple(sorted(((x,y,0),u))))
 deg=Counter(i for e in E for i in e)
 assert len(V)==3*L*L and len(E)==4*L*L
 assert all(deg[i]==(4 if i[2]==0 else 2) for i in V)
 # Signless incidence Gram Q^T Q = A + diag(deg), term-by-term.
 mats=Counter()
 for i,j in E:
  for a,b in product((i,j),repeat=2): mats[a,b]+=1
 for i,j in product(V,repeat=2):
  expected=deg[i] if i==j else int(tuple(sorted((i,j))) in E)
  assert mats[i,j]==expected
 z={i:1 if i[2]==0 else -1 for i in V}
 assert all(z[i]+z[j]==0 for i,j in E)
 # dual X=zz^T, diag1; all edges connect opposite z.
 dual=-2*sum(z[i]*z[j] for i,j in E)
 assert dual==sum(deg.values())
 dbar=F(sum(deg.values()),len(V))
 assert dbar==F(8,3) and dbar*dbar<8 # uniform D=2sqrt2
 # a spin-half product z-orientation saturates exact floor.
 Eproduct=F(sum(z[i]*z[j] for i,j in E),4*len(V))
 assert Eproduct==-dbar/8==F(-1,3)
 return dict(N=len(V),edges=len(E),D=[4,2,2],mean_D=str(dbar),uniform_D_squared=8,dual=dual,spin_half_product_floor=str(Eproduct))
# Fourier all k: D=diag(4,2,2), Schur 4-(|1+e^ix|²+|1+e^iy|²)/2 >=0.
# Bound |a|²,|b|²≤4, max at (0,0). Uniform eigen floor squared 8.
assert 4-F(4+4,2)==0

# Actual shuriken geometry: explicit standard 3-color Gram has diag1, off -1/2.
basis=[(-1,-1),(-1,1),(1,1),(1,-1),(0,-2),(2,0)]
def site(p):
 x,y=p;return (x%2==1 and y%2==1) or (x%4,y%4) in [(0,2),(2,0)]
def adj(p,q):
 x,y=p;u,v=q;r=(x-u)**2+(y-v)**2
 return r==2 or (r==4 and x%2 and u%2 and (x+1)//4==(u+1)//4 and (y+1)//4==(v+1)//4)
def nbr(p):
 x,y=p;return [(x+dx,y+dy)for dx,dy in product(range(-2,3),repeat=2)if site((x+dx,y+dy))and adj(p,(x+dx,y+dy))]
def shuriken(L):
 P=4*L;wrap=lambda p:(p[0]%P,p[1]%P)
 V=sorted({wrap((4*a+x,4*b+y))for a,b in product(range(L),repeat=2)for x,y in basis})
 N={p:set(map(wrap,nbr(p))) for p in V}
 assert all(len(N[p])==4 and p not in N[p] for p in V)
 E={tuple(sorted((p,q))) for p in V for q in N[p]}
 T={tuple(sorted((p,q,r))) for p,q in E for r in N[p]&N[q]}
 # All vertices each two triangles; all edges exactly one triangle.
 ec=Counter(e for t in T for e in combinations(t,2));vc=Counter(i for t in T for i in t)
 assert set(ec)==E and set(ec.values())=={1} and set(vc)==set(V) and set(vc.values())=={2}
 # alternating corners on original squares; every connector is color 2.
 col={p: ((p[0]+p[1])//2)%2 if p[0]%2 else 2 for p in V}
 assert all(len({col[p]for p in t})==3 for t in T)
 assert all(col[p]!=col[q] for p,q in E)
 # A+2I is triangle-incidence Gram, diagonal=2, edges=1.
 G=Counter((p,q) for t in T for p,q in product(t,repeat=2))
 for p,q in product(V,repeat=2):
  assert G[p,q]==(2 if p==q else int(tuple(sorted((p,q))) in E))
 # X_{ij}=G_color[color_i,color_j], G_color=3/2 I-1/2 ones (PSD).
 # trace(-A X)=2 sum_edges 1/2=#edges=2N exactly. X in kernel since each triangle has all colors.
 assert all(sum((F(1)if col[p]==s else F(-1,2))for p in t)==0 for t in T for s in range(3))
 assert len(E)==2*len(V)
 dual=len(E)
 for delta in (F(1,4),F(1,2),F(1),F(2)):
  corner=1+delta;conn=1-delta/(2+delta)
  assert conn>0 and F(4*corner+2*conn,6)>1
  # Triangle half-square + half diagonal increments; minimize a,b at a=b.
  # Schur residual c: delta/(2(2+delta)) + (conn-1)/2 = 0.
  assert delta/(2*(2+delta))+(conn-1)/2==0
 return dict(N=len(V),edges=len(E),triangles=len(T),uniform_D=2,dual=dual)
# Exact Fourier scalar proof controls. Square: four corners of affine bilinear.
for J in map(F,['.4','.45','.48','.5','.52','.55','.6']):
 vals=[2*(x+y)+4*J*x*y for x,y in product((-1,1),repeat=2)]
 assert min(vals)==-4*max(1-J,J)
# Triangular J=1/8 u/v polynomial and interior threshold:
assert F(141,25)==5+4*F(2,5)**2 and F(141,25)**2<32
# u=-1 gives 1+8v²-(5+4v²)v = (1-v)(1-2v)^2 exactly:
# More explicit polynomial multiplication, no float.
def conv(a,b):
 out=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):out[i+j]+=x*y
 return out
assert conv([1,-1],conv([1,-2],[1,-2]))==[1,-5,8,-4]
# Global weighted no-winding sufficient coordinate bound (k max step < shortest coordinate periods).
assert 6*2<20 and 6*1<8 and 4*2<4*4

# Direct exact replica identity for an arbitrary complex Gaussian-integer spin-half state.
# Gaussian-integer pairs, no real/complex floating arithmetic.
def plus(a,b):return a[0]+b[0],a[1]+b[1]
def times(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def conj(a):return a[0],-a[1]
def scal(a,n):return a[0]*n,a[1]*n
def dot(a,b):
 t=(0,0)
 for x,y in zip(a,b):t=plus(t,times(conj(x),y))
 return t
def tensor(v,w):return [times(x,y)for y in w for x in v]
def pauli(v,i,k):
 out=[(0,0)]*len(v)
 for b,z in enumerate(v):
  bit=(b>>i)&1
  if k==0:dest=b^(1<<i);phase=(1,0)
  elif k==1:dest=b^(1<<i);phase=(0,1-2*bit)
  else:dest=b;phase=(1-2*bit,0)
  out[dest]=times(z,phase)
 return out
def Sdot(v,i,j):
 # 4S_i.S_j = 2 swap_ij - I, exact scaled numerator.
 out=[(0,0)]*len(v)
 for b,z in enumerate(v):
  dest=b^(((b>>i)^(b>>j))&1)*((1<<i)|(1<<j))
  out[b]=plus(out[b],scal(z,-1));out[dest]=plus(out[dest],scal(z,2))
 n=dot(v,out);den=dot(v,v);assert n[1]==den[1]==0
 return F(n[0],4*den[0])
def moments(v,i):
 n=dot(v,v);assert n[1]==0
 out=[]
 for k in range(3):
  x=dot(v,pauli(v,i,k));assert x[1]==0;out.append(F(x[0],2*n[0]))
 return out
v=[(2,1),(1,-2),(3,0),(-1,1)];assert any(x!=0 for x in [moments(v,0)[1],moments(v,1)[1]])
c=[F(2),F(1)];J=F(3,5)
m=[moments(v,i)for i in range(2)];H=J*Sdot(v,0,1)
F_local=H-sum(c[i]*sum(x*x for x in m[i])for i in range(2))-J*sum(x*y for x,y in zip(*m))
rep=[]
for r in (2,3):
 w=v
 for _ in range(r-1):w=tensor(w,v)
 avg=sum(J*Sdot(w,2*a,2*a+1)for a in range(r))/r
 reserve=sum(c[i]*Sdot(w,2*a+i,2*b+i)for a,b in product(range(r),repeat=2)if a!=b for i in range(2))/(r*(r-1))
 cross=sum(J*Sdot(w,2*a,2*b+1)for a,b in product(range(r),repeat=2)if a!=b)/(r*(r-1))
 assert avg-reserve-cross==F_local
 rep.append(dict(copies=r,local_F=str(F_local),average_H=str(avg),moment_reserve=str(reserve),edge_moment=str(cross)))
# Shuriken triangle quota formula n-3*C(n,2)+6*C(n,3).
from math import comb
assert [n-3*comb(n,2)+6*comb(n,3) for n in range(4)]==[0,1,-1,0]
assert all(sum([0,1,-1,0][n]for n in p)>=0 for p in [(3,),(2,1),(1,1,1)])
out=dict(lieb_offlist=lieb(4),shuriken_actual=[shuriken(L)for L in (4,6,8)],replica_identity=rep)
print(json.dumps(out,indent=2))
