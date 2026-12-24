"""Exact lower energy bound on QMBL tJ/square_64_P_h8_J0.4 via 2x4 and 4x2 clusters."""
from itertools import product,combinations
from collections import Counter
import numpy as np
from fractions import Fraction

def local(Lx,Ly,J):
 n=Lx*Ly
 bonds=[(x*Ly+y,u*Ly+v) for x in range(Lx) for y in range(Ly) for u,v in [(x+1,y),(x,y+1)] if u<Lx and v<Ly]
 J=Fraction(J); scale=2*J.denominator; jj=int(J*scale)
 groups={}
 for state in product(range(3),repeat=n): # empty, up, down
  h=state.count(0); up=state.count(1); down=state.count(2)
  if up>=down:groups.setdefault((h,up,down),[]).append(state)
 def hop(state,i,j):
  s=list(state);s[i],s[j]=s[j],s[i]
  between=sum(x!=0 for x in state[min(i,j)+1:max(i,j)])
  return tuple(s), (-1)**between
 blocks={}
 for g,basis in groups.items():
  ix={s:k for k,s in enumerate(basis)}
  h=np.zeros((len(basis),len(basis)),dtype=np.int64)
  for k,s in enumerate(basis):
   for i,j in bonds:
    if s[i] and s[j] and s[i]!=s[j]:
     h[k,k]-=jj//2
     p=list(s);p[i],p[j]=p[j],p[i]
     h[ix[tuple(p)],k]+=jj//2
    elif bool(s[i])!=bool(s[j]):
     p,sgn=hop(s,i,j);h[ix[p],k]-=scale*sgn
  assert np.array_equal(h,h.T)
  blocks[g]=h
 es={holes:min(float(np.linalg.eigvalsh(h.astype(float))[0])/scale for g,h in blocks.items() if g[0]==holes) for holes in range(n+1)}
 return scale,blocks,es
def certificate():
    scale,blocks,_=local(2,4,"0.4")
    # H_cluster - mu * holes >= -2.71725, mu = -1.26297.
    # all H blocks are exact integer matrices, scaled by scale.
    q=100000;mu=-126297;c=-271725
    margin_min=None
    for (holes,up,down),H in blocks.items():
        if up-down>1: continue # SU(2) ensures minimal Sz captures all eigenvalues
        A=q*H+scale*(-mu*holes-c)*np.eye(len(H),dtype=np.int64)
        R=np.rint(np.linalg.cholesky(A.astype(float)-np.eye(len(A))*1)*10000000).astype(np.int64).astype(object)
        D=A.astype(object)*10000000**2-R@R.T
        assert np.array_equal(D,D.T)
        margin=min(D[i,i]-sum(abs(x) for j,x in enumerate(row) if j!=i) for i,row in enumerate(D))
        assert margin>0,(holes,up,down,margin)
        margin_min=margin if margin_min is None else min(margin_min,margin)
    E=Fraction(1,5)*(Fraction(c,q)+Fraction(mu,q))
    return len(blocks),max(map(len,blocks.values())), margin_min,E
def coverage():
    N=8
    sites=list(product(range(N),repeat=2))
    edges={tuple(sorted((x, ((x[0]+i)%N,(x[1]+j)%N)))) for x in sites for i,j in [(1,0),(0,1)]}
    cover=Counter();weight=Counter()
    for Lx,Ly in [(2,4),(4,2)]:
        for x,y in sites:
            def site(i,j):return ((x+i)%N,(y+j)%N)
            for i in range(Lx):
                for j in range(Ly):
                    weight[site(i,j)]+=1
                    for a,b in [(i+1,j),(i,j+1)]:
                        if a<Lx and b<Ly:cover[tuple(sorted((site(i,j),site(a,b))))]+=1
    assert cover=={e:10 for e in edges}
    assert weight=={x:16 for x in sites}
    # There are 128 embedded clusters, 16 includes each site, 10 includes each bond.
    # Sum: 10 H - 16 mu H_holes >= 128 c; divide 10*64, H_holes=8.
if __name__=="__main__":
    coverage()
    print(certificate())

