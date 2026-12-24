"""Zero-sum pair-operator gauges for exact weighted 3x3 lower bound."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
import numpy as np,time,itertools,json
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
from base import basis,pos,geometry,coefficients
from pathlib import Path

def gauges():
 # Three D4-related displacements with two inequivalent orbits each.
 out=[]
 for i,j in itertools.combinations(range(9),2):
  dx,dy=sorted(abs(a-b) for a,b in zip(pos[i],pos[j]));
  if (dx,dy)==(0,1):k,g=0,2 if 4 in (i,j) else -1
  elif (dx,dy)==(1,1):k,g=1,1 if 4 in (i,j) else -1
  elif (dx,dy)==(0,2):k,g=2,-2 if (sum(v==1 for v in pos[i])==1 and sum(v==1 for v in pos[j])==1) else 1
  else:continue
  out.append((i,j,k,g))
 assert [sum(g for i,j,k0,g in out if k0==k) for k in range(3)]==[0,0,0]
 return out

def build(ne):
 E,U=geometry();G=gauges();b=basis(ne);idx={s:i for i,s in enumerate(b)};n=len(b)
 rows=[[] for _ in range(20)];cols=[[] for _ in rows];vals=[[] for _ in rows]
 def add(t,i,j,v):
  if v:rows[t].append(i);cols[t].append(j);vals[t].append(v)
 for k,(a,d) in enumerate(b):
  for i,t in enumerate(U):
   ni=(a>>i)&1;mi=(d>>i)&1;add(2+t,k,k,ni*mi);add(5+t,k,k,-(ni+mi))
  for i,j,t in E:
   mm=(1<<i)|(1<<j);between=((1<<j)-1)^((1<<(i+1))-1)
   if ((a>>i)^(a>>j))&1:add(t,idx[(a^mm,d)],k,-(-1)**(a&between).bit_count())
   if ((d>>i)^(d>>j))&1:add(t,idx[(a,d^mm)],k,-(-1)**(d&between).bit_count())
  for i,j,t,g in G:
   ni=(a>>i)&1;nj=(a>>j)&1;mi=(d>>i)&1;mj=(d>>j)&1
   add(8+t,k,k,g*(ni+mi)*(nj+mj));add(11+t,k,k,g*(ni-mi)*(nj-mj))
   mm=(1<<i)|(1<<j);between=((1<<j)-1)^((1<<(i+1))-1);asgn=(-1)**(a&between).bit_count();dsgn=(-1)**(d&between).bit_count()
   # exchange term 4 S_i.S_j, sign in separate-spin fermionic convention
   if (ni!=nj and mi!=mj):
    if ni==mj and nj==mi:add(11+t,idx[(a^mm,d^mm)],k,-2*g*asgn*dsgn)
    if ni==mi and nj==mj:add(17+t,idx[(a^mm,d^mm)],k,g*asgn*dsgn)
   if ni!=nj:add(14+t,idx[(a^mm,d)],k,-g*asgn)
   if mi!=mj:add(14+t,idx[(a,d^mm)],k,-g*dsgn)
 A=[coo_matrix((v,(r,c)),shape=(n,n),dtype=np.int64).tocsr() for r,c,v in zip(rows,cols,vals)]
 assert all((a-a.T).nnz==0 for a in A)
 # omit dependent nearest hop gauge identical linear combo of original two hopping weights
 return A[:14]+A[15:]

def main():
 t=time.time();B={};rng=np.random.default_rng(123);starts={}
 p,c,q=coefficients();p=np.r_[p/q,np.zeros(11),c/q]
 # build only active near-density sectors first
 active=[6,7,8,9,10];cache={}
 def setup(ne):
  if ne not in B:
   B[ne]=[a.astype(float) for a in build(ne)];starts[ne]=rng.standard_normal(B[ne][0].shape[0]);print('built',ne,'time',time.time()-t,flush=True)
 def eval_one(ne,p):
  setup(ne);A=B[ne];M=sum(x*a for x,a in zip(p[:-1],A) if x!=0.)
  if M.shape[0]==1:e=M[0,0];v=np.ones(1)
  else:
   es,V=eigsh(M,k=1,which='SA',tol=2e-8,ncv=16,maxiter=10000,v0=starts[ne]);e=es[0];v=V[:,0];starts[ne]=v
  return e,np.array([v@(a@v) for a in A])
 def evals(p):
  key=(tuple(p[:-1]),tuple(active));
  if cache.get('key')==key:return cache['ans']
  E,D=zip(*(eval_one(ne,p) for ne in active));ans=np.array(E),np.array(D);cache.update(key=key,ans=ans);return ans
 obj=np.zeros(len(p));obj[5:8]=-.875*np.array([4,4,1])/6;obj[-1]=-1/6
 W=np.zeros((2,len(p)));W[0,:2]=[4,8];W[1,2:5]=[4,4,1]
 cons=[dict(type='eq',fun=lambda p:W@p-[12,48],jac=lambda p:W),dict(type='ineq',fun=lambda p:evals(p)[0]-p[-1],jac=lambda p:np.c_[evals(p)[1],-np.ones(len(active))])]
 for r in range(3):
  def cb(x):
   if cb.i%3==0:print('step',r,cb.i,float(obj@x),min(evals(x)[0]-x[-1]),time.time()-t,flush=True);print('p',list(x),flush=True)
   cb.i+=1
  cb.i=0
  res=minimize(lambda x:obj@x,p,jac=lambda x:obj,method='SLSQP',bounds=[(.05,5)]*2+[(0,20)]*3+[(-5,10)]*3+[(-3,3)]*11+[(None,None)],constraints=cons,callback=cb,options={'maxiter':35,'ftol':1e-8});p=res.x
  print('opt',r,float(obj@p),list(p),res.message,flush=True)
  vals=[]
  for ne in range(19):
   if ne in active:e=eval_one(ne,p)[0]
   else:
    e=eval_one(ne,p)[0];del B[ne];del starts[ne]
   vals.append(e);print('sector',ne,e-p[-1],flush=True)
  actual=p.copy();actual[-1]=min(vals)-.005
  Path(f'round{r}.json').write_text(json.dumps(dict(p=actual.tolist(),bound=float(-obj@actual),sector_energies=vals)))
  viol=[ne for ne,e in enumerate(vals) if e<p[-1]-1e-6 and ne not in active]
  if not viol:break
  active=sorted(set(active)|set(viol));p[-1]=min(vals)-.001
if __name__=='__main__':main()
