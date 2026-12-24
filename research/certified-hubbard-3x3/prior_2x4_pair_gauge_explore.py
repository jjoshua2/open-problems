"""Original Hubbard dual: additional pair gauges in 2x4 cluster."""
from itertools import product,combinations
from collections import defaultdict,Counter
from scipy.sparse import csr_matrix,coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
import numpy as np
from fractions import Fraction as F
import json,time
pos=[divmod(i,4) for i in range(8)]
Rx=[(1-x)*4+y for x,y in pos];Ry=[x*4+3-y for x,y in pos]
def geometry():
 # Local orbits under two reflections, grouped by global distance orbit under D4.
 orbits=defaultdict(list)
 for i,j in combinations(range(8),2):
  x,y=pos[i];u,v=pos[j];g=tuple(sorted((abs(x-u),abs(y-v))))
  o=min(tuple(sorted((i,j))),tuple(sorted((Rx[i],Rx[j]))),tuple(sorted((Ry[i],Ry[j]))),tuple(sorted((Rx[Ry[i]],Rx[Ry[j]]))))
  orbits[g,o].append((i,j))
 groups=defaultdict(list)
 for (g,o),pairs in sorted(orbits.items()):groups[g].append(pairs)
 # baseline physical four hopping classes and all local on-site classes
 E=[(i,j,0 if y in (0,3) else 1) for i,(x,y) in enumerate(pos) for j in [(1-x)*4+y] if i<j]
 E += [(x*4+y,x*4+y+1,2 if y in (0,2) else 3) for x in range(2) for y in range(3)]
 U=[0 if i%4 in (0,3) else 1 for i in range(8)]
 # Gauge basis: each local D2 pair orbit has a separate weight; cancel
 # translational/orientation sum against one reference orbit of same D4 distance.
 gauges=[]
 for g,orbs in sorted(groups.items()):
  if len(orbs)<2:continue
  ref=orbs[-1]
  for orb in orbs[:-1]:
   # balanced pair list +len(ref) and -len(orb)
   pair_list=[(i,j,len(ref)) for i,j in orb]+[(i,j,-len(orb)) for i,j in ref]
   for typ in (['S','D'] if g==(0,1) else ['T','S','D']):
    gauges.append((g,typ,pair_list))
 return E,U,gauges
def mask(a):return sum(1<<i for i in a)
def basis(ne):
 u=(ne+1)//2;d=ne//2;n=8
 return list(product((mask(a) for a in combinations(range(n),u)),(mask(a) for a in combinations(range(n),d))))
def sign_hop(s,i,j):
 return (-1)**(s&(((1<<j)-1)^((1<<(i+1))-1))).bit_count()
def build():
 E,U,gauges=geometry();B={}
 for ne in range(17):
  b=basis(ne);idx={s:i for i,s in enumerate(b)}
  m=8+len(gauges);rows=[[] for _ in range(m)];cols=[[] for _ in range(m)];vals=[[] for _ in range(m)]
  def add(t,i,j,v):
   if v:rows[t].append(i);cols[t].append(j);vals[t].append(v)
  for k,(a,d) in enumerate(b):
   for i,t in enumerate(U):
    ni=(a>>i)&1;mi=(d>>i)&1
    add(4+t,k,k,4*ni*mi);add(6+t,k,k,-4*(ni+mi))
   def hop(i,j,t,w):
    mm=(1<<i)|(1<<j)
    if ((a>>i)^(a>>j))&1:add(t,idx[(a^mm,d)],k,-4*w*sign_hop(a,i,j))
    if ((d>>i)^(d>>j))&1:add(t,idx[(a,d^mm)],k,-4*w*sign_hop(d,i,j))
   for i,j,t in E:hop(i,j,t,1)
   for t,(g,typ,pl) in enumerate(gauges,8):
    for i,j,w in pl:
     ai=(a>>i)&1;aj=(a>>j)&1;di=(d>>i)&1;dj=(d>>j)&1
     if typ=='T':hop(i,j,t,w)
     elif typ=='D':add(t,k,k,4*w*(ai+di)*(aj+dj))
     else:
      add(t,k,k,w*(ai-di)*(aj-dj))
      if ai==dj==1 and di==aj==0 or di==aj==1 and ai==dj==0:
       mm=(1<<i)|(1<<j)
       # S_i^+ S_j^- = - c_iup^dag c_jup c_jdn^dag c_idn in spin-separated ordering.
       sg=-sign_hop(a,i,j)*sign_hop(d,i,j)
       add(t,idx[(a^mm,d^mm)],k,2*w*sg)
  B[ne]=[coo_matrix((v,(r,c)),shape=(len(b),)*2,dtype=np.int64).tocsr() for r,c,v in zip(rows,cols,vals)]
  assert all((a-a.T).nnz==0 for a in B[ne])
 return B
def optimize(B,density=.875):
 E,U,gauges=geometry();m=len(gauges);M=8+m
 groups=sorted(B);mats={h:[a.astype(float)/4 for a in B[h]] for h in groups}
 rng=np.random.default_rng(37);starts={h:rng.standard_normal(B[h][0].shape[0]) for h in groups};cache={}
 def evals(p):
  x=p[:-1];key=tuple(x)
  if cache.get('key')==key:return cache['ans']
  E=[];D=[]
  for h in groups:
   A=sum(a*w for a,w in zip(mats[h],x))
   if A.shape[0]==1:l=[A[0,0]];v=np.ones(1)
   else:l,v=eigsh(A,k=1,which='SA',tol=2e-9,v0=starts[h],maxiter=15000);v=v[:,0]
   E.append(l[0]);D.append([float(v@(a@v)) for a in mats[h]])
  ans=(np.array(E),np.array(D));cache.update(key=key,ans=ans);return ans
 def fun(p):return -(p[-1]+4*density*(p[6]+p[7]))/5
 def jac(p):return -np.r_[np.zeros(6),4*density/5,4*density/5,np.zeros(m),.2]
 W=np.zeros((2,M+1));W[0,:4]=[2,2,4,2];W[1,4:6]=[4,4]
 cons=[{'type':'eq','fun':lambda p:W@p-[10,40],'jac':lambda p:W},
 {'type':'ineq','fun':lambda p:evals(p)[0]-p[-1],'jac':lambda p:np.c_[evals(p)[1],-np.ones(len(groups))]}]
 p0=np.r_[[.54743,1.56385,.81386,1.261,2.62738,7.37262,.55482,1.54786],np.zeros(m),-12.5221]
 bounds=[(.05,5)]*4+[(0,10)]*2+[(-5,7)]*2+[(-2,2)]*m+[(None,None)]
 def cb(p):
  if cb.i%5==0:print(cb.i,fun(p),float(min(evals(p)[0]-p[-1])),list(p),flush=True)
  cb.i+=1
 cb.i=0
 res=minimize(fun,p0,jac=jac,method='SLSQP',bounds=bounds,constraints=cons,callback=cb,options={'maxiter':100,'ftol':1e-8})
 print(res,evals(res.x)[0],flush=True)
 print('weights',list(res.x),flush=True)
 return res
if __name__=='__main__':
 E,U,g=geometry();print('gauges',len(g),[(x,y,len(z)) for x,y,z in g],flush=True)
 B=build();optimize(B)

