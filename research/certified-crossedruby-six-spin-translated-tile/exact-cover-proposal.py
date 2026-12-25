import itertools,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import coo_matrix
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1));base={(0,-1,1),(0,0,0),(0,0,5),(1,-1,2),(1,-1,3),(1,0,4)}
def rot(v):x,y,i=v;return -y,x+y,(i+1)%6
for Lx,Ly in[(4,4),(6,6),(8,8),(4,6),(6,8),(9,9),(12,12)]:
 sites=list(itertools.product(range(Lx),range(Ly),range(6)));idx={s:i for i,s in enumerate(sites)}
 B=set();b=base
 for k in range(6):
  for a,c in itertools.product(range(Lx),range(Ly)):B.add(tuple(sorted(((x+a)%Lx,(y+c)%Ly,i)for x,y,i in b)))
  b=set(map(rot,b))
 B=sorted(B);rows=[];cols=[]
 for j,s in enumerate(B):
  assert len(s)==6
  for x in s:rows.append(idx[x]);cols.append(j)
 A=coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(sites),len(B))).tocsr()
 assert np.all(np.asarray(A.sum(1)).ravel()==3)
 # solve packing max, record actual exact cover if feasible
 r=milp(-np.ones(len(B)),integrality=np.ones(len(B)),bounds=Bounds(0,1),constraints=LinearConstraint(A,0,1),options={'time_limit':5.0})
 if r.x is None:print(Lx,Ly,'no solution',r.message,flush=True);continue
 z=np.rint(r.x).astype(int);assert np.max(A@z)<=1
 print(Lx,Ly,'max chosen',z.sum(),'of',Lx*Ly,'status',r.message,flush=True)
 if z.sum()==Lx*Ly:
  print('EXACT COVER',Lx,Ly,[B[i]for i in np.flatnonzero(z)],flush=True);break
