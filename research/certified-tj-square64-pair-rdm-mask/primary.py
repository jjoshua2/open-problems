import numpy as np
from itertools import combinations,product
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from fractions import Fraction as F
# site-major physical modes, index 2i up,2i+1 down.
Lx,Ly=4,2;N=8;coords=list((x,y)for y in range(Ly)for x in range(Lx));edges=[(i,j)for i,j in combinations(range(N),2)if sum(abs(a-b)for a,b in zip(coords[i],coords[j]))==1]
def act(b,i,create):
 if bool(b>>i&1)==create:return None
 return b^(1<<i),(-1)**((b&((1<<i)-1)).bit_count())
def seq(b,ops):
 sg=1
 for i,c in ops:
  z=act(b,i,c)
  if z is None:return None
  b,s=z;sg*=s
 return b,sg
def gen(h,J):
 n=(8-h)//2;states=[]
 for U in combinations(range(N),n):
  rem=set(range(N))-set(U)
  for V in combinations(sorted(rem),n):states.append(sum(1<<(2*i)for i in U)+sum(1<<(2*i+1)for i in V))
 idx={b:i for i,b in enumerate(states)};rows=[];cols=[];vals=[];kin=[];exc=[]
 for c,b in enumerate(states):
  for i,j in edges:
   for a,d in ((i,j),(j,i)):
    for sp in (0,1):
     if b&(3<<(2*a)):continue
     z=seq(b,[(2*d+sp,False),(2*a+sp,True)])
     if z:
      rows.append(idx[z[0]]);cols.append(c);vals.append(-z[1]*J.denominator*2)
   if ((b>>(2*i))&3 in (1,2))and ((b>>(2*j))&3 in (1,2)):
    ai=(b>>(2*i))&3;aj=(b>>(2*j))&3
    if ai!=aj:
     rows.append(c);cols.append(c);vals.append(-J.numerator)
     # spin exchange sign local via literal S_i^- S_j^+ and adjoint
     if ai==1:z=seq(b,[(2*i,False),(2*i+1,True),(2*j+1,False),(2*j,True)])
     else:z=seq(b,[(2*i+1,False),(2*i,True),(2*j,False),(2*j+1,True)])
     assert z is not None
     rows.append(idx[z[0]]);cols.append(c);vals.append(J.numerator*z[1])
 H=coo_matrix((vals,(rows,cols)),shape=(len(states),len(states)),dtype=np.int64).tocsr()
 assert (H!=H.T).nnz==0
 item=next(z for z in W if F(z['J'])==J)['tiles'][str(h)]
 w=np.array(item['q'],np.int64);sign=item['spinflip'];assert len(w)==len(states)
 perm=[idx[((b&0x5555)<<1)|((b&0xaaaa)>>1)]for b in states]
 assert sign in (-1,1) and np.array_equal(w[perm],sign*w)
 assert np.array_equal(H[perm,:][:,perm].toarray(),H.toarray())
 assert max(abs(w))*sum(abs(H).sum(axis=1).A1)<2**60
 norm=sum(int(x)**2 for x in w);res=H@w;num=sum(int(a)*int(b)for a,b in zip(w,res));E=F(num,norm*2*J.denominator)
 occ=[F(sum(int(w[k])**2 for k,b in enumerate(states)if b&(3<<(2*i))),norm)for i in range(N)]
 return E,occ,w.tolist(),sign

import json
from pathlib import Path
W=json.loads(Path('tile_witness.json').read_text())
allout=[]
for J,h in [(F(2,5),8),(F(1,5),14)]:
 tiles={q:gen(q,J)for q in (0,2)}
 owner={(x,y):(2*(y//2)+x//4,(y%2)*4+x%4)for x,y in product(range(8),repeat=2)}
 seam=[];ninside=0
 for x,y in owner:
  for dx,dy in [(1,0),(0,1)]:
   a,i=owner[x,y];b,j=owner[(x+dx)%8,(y+dy)%8]
   if a==b:ninside+=1
   else:seam.append((a,b,i,j))
 assert ninside==80 and len(seam)==48
 best=None
 for p in combinations(range(8),h//2):
  E=sum(tiles[2 if a in p else 0][0]for a in range(8))
  E-=J/4*sum(tiles[2 if a in p else 0][1][i]*tiles[2 if b in p else 0][1][j]for a,b,i,j in seam)
  if best is None or E<best[0]:best=(E,p)
 U,p=best;acap=(U+4*h+J*F(5*64-9*h,4))/(2-J/2)
 print('ROWS',h,float(U),float(acap),p)
 allout.append(dict(h=h,J=str(J),U=str(U),A=str(acap),layout=list(p),tiles={str(q):dict(energy=str(E),n=list(map(str,n)),q=w,spinflip=s)for q,(E,n,w,s)in tiles.items()}))
assert allout==W
print('exact 8x8 pure tile Rayleigh both PASS')
