import numpy as np,json,itertools
from fractions import Fraction as F
from math import ceil
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
base=sorted([(0,-1,1),(0,0,0),(0,0,5),(1,-1,2),(1,-1,3),(1,0,4)])
def nb(v):
 x,y,i=v;out={(x,y,(i+1)%6),(x,y,(i-1)%6)}
 for k in (i,(i-1)%6):
  dx,dy=D[k];out|={(x+dx,y+dy,(k+3)%6),(x+dx,y+dy,(k+4)%6)}
 return out
assert sorted(v[2]for v in base)==list(range(6))
E=[(i,j)for i,v in enumerate(base)for j,w in enumerate(base)if i<j and w in nb(v)];assert len(E)==10
rows=[]
for dim in (2,3):
 states=[t for t in itertools.product(range(dim),repeat=6)if sum(t)==3*(dim-1)];idx={t:i for i,t in enumerate(states)};N=len(states)
 H=np.zeros((N,N),np.int64)
 for i,t in enumerate(states):
  for a,b in E:
   H[i,i]+=(2*t[a]-1)*(2*t[b]-1)if dim==2 else (t[a]-1)*(t[b]-1)
   for s in(-1,1):
    if 0<=t[a]+s<dim and 0<=t[b]-s<dim:
     z=list(t);z[a]+=s;z[b]-=s;H[idx[tuple(z)],i]+=2 if dim==2 else 1
 assert np.array_equal(H,H.T);perm=[idx[tuple(dim-1-x for x in t)]for t in states];assert np.array_equal(H,H[np.ix_(perm,perm)])
 e,V=np.linalg.eigh(H.astype(float));q=V[:,0];p=1 if q@q[perm]>=0 else -1;v=q+p*q[perm];v/=np.linalg.norm(v);q=[round(x*2**48)for x in v]
 for i,j in enumerate(perm):
  if i<j:q[j]=p*q[i]
  elif i==j and p<0:q[i]=0
 assert all(q[j]==p*q[i]for i,j in enumerate(perm))
 norm=sum(x*x for x in q);num=sum(int(H[i,j])*q[i]*q[j]for i in range(N)for j in range(N)if H[i,j]);e=F(num,norm*6*(4 if dim==2 else 1));U=F(ceil(e*10**9),10**9)
 print('dim',dim,'parity',p,'N',N,'norm',norm,'num',num,'exact',str(e),'outward',str(U),flush=True)
 rows.append(dict(dim=dim,base=base,bonds=E,parity=p,q=q,norm=str(norm),num=str(num),raw=str(e),upper=str(U)))
print('WITNESS',json.dumps(rows,separators=(',',':')))