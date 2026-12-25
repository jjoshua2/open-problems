import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np,json,zlib,base64,hashlib
from fractions import Fraction as F
from pathlib import Path
from trial import N,states,ix,edges,S
from geom import adj
from itertools import product
import sys,time
D=json.load(open('trial12.json'));raw=zlib.decompress(base64.b64decode(D['half']));assert hashlib.sha256(raw).hexdigest()==D['decoded_half_sha256']
v=np.frombuffer(raw,dtype='<i2').astype(np.int64);v=np.concatenate([v,D['sgn']*v[::-1]]);assert len(v)==len(states)
p=np.zeros(1<<N,np.int64);p[states]=v
allstate=np.arange(len(p),dtype=np.int32);norm=int(p@p);assert p.size*30000**2<2**63 and (3*len(edges))**2*norm<2**63
def op(V,i,a):
 if a==0:return V[...,allstate^(1<<i)]
 sign=2*((allstate>>i)&1)-1
 return V[...,allstate^(1<<i)]*sign if a==1 else V*sign
def hv(V):
 U=np.zeros_like(V)
 for i,j in edges:
  f=((allstate>>i)^(allstate>>j))&1
  U+=(1-2*f)*V+2*f*V[...,allstate^(f*((1<<i)|(1<<j)))]
 return U
def dot(A,B):
 # Exact integer BLAS route: absolute-product sum ≤product row norms,
 # and integer operands/products/partial sums bounded strictly below 2^53.
 a=max(int(x@x)for x in A);b=max(int(x@x)for x in B);assert 0<=a<=(3*len(edges))**2*norm and 0<=b<=(3*len(edges))**2*norm
 assert a*b<2**106 # also all int64 accumulation paths exact
 if '--int' in sys.argv:return A@B.T
 C=A.astype(float)@B.astype(float).T
 assert np.isfinite(C).all() and np.array_equal(C,C.astype(np.int64))
 R=C.astype(np.int64)
 # deterministic row/column alternate literal integer references
 for i,j in [(0,0),(len(A)-1,len(B)-1),(len(A)//2,len(B)//2)]:
  assert int(A[i]@B[j])==int(R[i,j])
 return R
def solve(orientation):
 if orientation=='vertical':dx,dy=0,4
 elif orientation=='horizontal':dx,dy=8,0
 else:raise ValueError(orientation)
 seams=[(i,j)for i,P in enumerate(S)for j,(x,y)in enumerate(S)if adj(P,(x+dx,y+dy))]
 print('seams',orientation,seams)
 side=[]
 for sites in [sorted({i for i,j in seams}),sorted({j for i,j in seams})]:
  labels=[(-1,-1)]+list(product(sites,range(3)))
  A=np.array([p]+[op(p,i,a)for i,a in labels[1:]],dtype=np.int64)
  G=dot(A,A);H=dot(A,hv(A));assert np.array_equal(G,G.T) and np.array_equal(H,H.T)
  P={(i,a):dot(A,op(A,i,a))for i in sites for a in range(3)}
  assert all(np.array_equal(x,x.T if a!=1 else -x.T)for (i,a),x in P.items())
  side.append((labels,G,H,P));print(orientation,'side',sites,'done',time.time()-start,flush=True)
 L,GL,HL,PL=side[0];R,GR,HR,PR=side[1]
 terms=[[(0,0,1)],[(L.index((i,a)),R.index((j,a)),(-1 if a==1 else 1))for i,j in seams for a in range(3)]]
 def pair(u,w,opL,opR):
  return sum(c*d*int(opL[i,k])*int(opR[j,l])for i,j,c in u for k,l,d in w)
 G=[];H=[]
 for u in terms:
  gg=[];hh=[]
  for w in terms:
   gg.append(pair(u,w,GL,GR))
   hh.append(pair(u,w,HL,GR)+pair(u,w,GL,HR)+sum((-1 if a==1 else 1)*pair(u,w,PL[i,a],PR[j,a]) for i,j in seams for a in range(3)))
  G.append(gg);H.append(hh)
 assert G[0][0]==norm**2 and G[0][1]==G[1][0]==0 and H[0][1]==H[1][0]==G[1][1]
 # H00 same as two separate tile sums; H01=<P|H|V P>=<V²> since single endpoint moments0 even after local H action due flip/Mz symmetry.
 assert H[0][0]==2*norm*int(p@hv(p))
 # rational scan small amplitude; raw V dimensionless Pauli product, optimize exact.
 best=None
 for den in [10000]:
  for num in range(-2000,1):
   q=[den,num]
   g=sum(q[i]*q[j]*G[i][j]for i,j in product(range(2),repeat=2));h=sum(q[i]*q[j]*H[i][j]for i,j in product(range(2),repeat=2));assert g>0
   e=F(h,4*2*N*g)
   if best is None or e<best[0]:best=(e,num,den,g,h)
 out=dict(orientation=orientation,G=G,H=H,coeff=[best[2],best[1]],norm=best[3],raw=best[4],site=str(best[0]),seams=seams)
 print(json.dumps(out),float(best[0]),flush=True);return out
start=time.time();rows=[solve(x)for x in ['vertical','horizontal'] if x in sys.argv or not ({'vertical','horizontal'}&set(sys.argv))]
Path('seam_rows'+('-int'if '--int'in sys.argv else '')+'.json').write_text(json.dumps(rows,indent=2)+'\n')
