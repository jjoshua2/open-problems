from itertools import product,combinations
from collections import Counter
from scipy.sparse import csr_matrix,coo_matrix,eye,diags
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
import numpy as np
from fractions import Fraction

def build():
 Lx=2;Ly=4;n=8
 edges=[(x*Ly+y,(x+1)*Ly+y,0 if y in (0,Ly-1) else 1) for x in range(Lx-1) for y in range(Ly)]
 edges += [(x*Ly+y,x*Ly+y+1,2 if y in (0,Ly-2) else 3) for x in range(Lx) for y in range(Ly-1)]
 def mask(a):return sum(1<<i for i in a)
 out={}
 for ne in range(2*n+1):
  u=(ne+1)//2;d=ne//2
  b=list(product((mask(a) for a in combinations(range(n),u)),(mask(a) for a in combinations(range(n),d))))
  idx={s:i for i,s in enumerate(b)}
  rows=[[] for _ in range(8)]; cols=[[] for _ in range(8)]; vals=[[] for _ in range(8)]
  def add(t,i,j,v):
   if v: rows[t].append(i);cols[t].append(j);vals[t].append(v)
  for j,(U,D) in enumerate(b):
   for i in range(n):
    t=0 if i%Ly in (0,Ly-1) else 1
    u_occ=(U>>i)&1;d_occ=(D>>i)&1
    add(4+t,j,j,u_occ*d_occ);add(6+t,j,j,-(u_occ+d_occ))
   for i,k,t in edges:
    m=(1<<i)|(1<<k);between=((1<<k)-1)^((1<<(i+1))-1)
    for spin in [0,1]:
     s=[U,D][spin]
     if ((s>>i)^(s>>k))&1:
      p=[U,D];p[spin]^=m;sgn=(-1)**((s&between).bit_count())
      add(t,idx[tuple(p)],j,-sgn)
  A=[coo_matrix((vs,(r,c)),shape=(len(b),)*2,dtype=np.int64).tocsr() for r,c,vs in zip(rows,cols,vals)]
  assert all((a-a.T).nnz==0 for a in A)
  out[ne]=A
 return out,edges

def optimize(B):
 groups=sorted(B)
 mats={h:[a.astype(float) for a in B[h]] for h in groups}
 rng=np.random.default_rng(5); starts={h:rng.standard_normal(B[h][0].shape[0]) for h in groups}
 cache={}
 def evals(p):
  x=p[:8];key=tuple(x)
  if cache.get("key")==key:return cache["ans"]
  e=[];ds=[]
  for h in groups:
   M=sum(a*w for a,w in zip(mats[h],x))
   if M.shape[0]==1:l=np.array([M[0,0]]);v=np.ones(1)
   else:l,v=eigsh(M,k=1,which='SA',tol=2e-9,v0=starts[h]);v=v[:,0]
   e.append(float(l[0]));ds.append([float(v@(a@v)) for a in mats[h]])
  ans=(np.array(e),np.array(ds));cache.update(key=key,ans=ans);return ans
 def fun(p):return -(p[8]+4*(p[6]+p[7]))/5
 def jac(p):return -np.array([0,0,0,0,0,0,.8,.8,.2])
 cons=[{'type':'eq','fun':lambda p:np.dot(p[:4],[2,2,4,2])-10,'jac':lambda p:np.array([2,2,4,2,0,0,0,0,0])},
       {'type':'eq','fun':lambda p:np.dot(p[4:6],[4,4])-40,'jac':lambda p:np.array([0,0,0,0,4,4,0,0,0])},
       {'type':'ineq','fun':lambda p:evals(p)[0]-p[8],'jac':lambda p:np.c_[evals(p)[1],-np.ones(len(groups))]}]
 def cb(p):print('step',p,fun(p),flush=True)
 res=minimize(fun,[1,1,1,1,5,5,2.5,2.5,-25],jac=jac,method='SLSQP',bounds=[(.05,5)]*4+[(0,10)]*2+[(-6,6)]*2+[(None,None)],constraints=cons+[{'type':'eq','fun':lambda p:np.array([p[6]-p[4]/2,p[7]-p[5]/2]),'jac':lambda p:np.array([[0,0,0,0,-.5,0,1,0,0],[0,0,0,0,0,-.5,0,1,0]])}],callback=cb,options={'maxiter':100,'ftol':1e-9})
 print(res,evals(res.x)[0],flush=True);return res
def reduce(ne,A):
 n=8;u=(ne+1)//2;d=ne//2
 def mask(a):return sum(1<<i for i in a)
 states=list(product((mask(a) for a in combinations(range(n),u)),(mask(a) for a in combinations(range(n),d))))
 ix={s:i for i,s in enumerate(states)}
 assert len(states)==A.shape[0]
 perms=[[((1-i//4)*4+i%4) for i in range(n)],[(i//4)*4+3-i%4 for i in range(n)]]
 def f(s,p):
  a=[p[i] for i in range(n) if s>>i&1]
  return mask(a),(-1)**sum(a[i]>a[j] for i in range(len(a)) for j in range(i+1,len(a)))
 refl=[]
 for p in perms:
  pairs=[(f(a,p),f(b,p)) for a,b in states]
  indices=np.array([ix[(a,b)] for ((a,s),(b,t)) in pairs])
  sign=np.array([s*t for ((a,s),(b,t)) in pairs],dtype=np.int64)
  R=coo_matrix((sign,(indices,np.arange(len(states)))),shape=A.shape).tocsr()
  assert np.array_equal(indices[indices],np.arange(len(states))) and np.all(sign*sign[indices]==1)
  assert (R@A-A@R).nnz==0
  refl.append((indices,sign,R))
 X,sx,Rx=refl[0];Y,sy,Ry=refl[1]
 assert (Rx@Ry-Ry@Rx).nnz==0
 XY=X[Y];sxy=sy*sx[Y]
 visited=set();orbits=[]
 for i in range(len(states)):
  if i in visited:continue
  orb=[i,int(X[i]),int(Y[i]),int(XY[i])]
  visited.update(orb)
  orbits.append((orb,[1,int(sx[i]),int(sy[i]),int(sxy[i])]))
 assert len(visited)==len(states)
 rank=0
 for ex,ey in product((-1,1),repeat=2):
  rows=[];cols=[];vals=[];ncols=0
  for orb,sgn in orbits:
   v=Counter()
   for j,s,t in zip(orb,sgn,[1,ex,ey,ex*ey]):v[j]+=s*t
   v={j:x for j,x in v.items() if x}
   if not v:continue
   z=abs(next(iter(v.values())));assert {abs(x) for x in v.values()}=={z}
   for j,x in v.items():rows.append(j);cols.append(ncols);vals.append(x//z)
   ncols+=1
  if ncols==0:continue
  V=coo_matrix((vals,(rows,cols)),shape=(len(states),ncols),dtype=np.int64).tocsr()
  assert (Rx@V-ex*V).nnz==0 and (Ry@V-ey*V).nnz==0
  G=(V.T@V).tocsr()
  assert np.all(G.diagonal()>0) and (G-diags(G.diagonal())).nnz==0
  rank+=ncols
  yield (ex,ey),(V.T@A@V).toarray()
 assert rank==len(states)
def cert():
 B,edges=build()
 p=np.array([12821,177491,74922,159844,11726,988274,5863,494137],dtype=np.int64)
 assert p[:4]@[2,2,4,2]==1000000
 assert p[4:6]@[4,4]==4000000
 c=-2380800;q=100000;S=2**14
 margins=[]
 for ne,A in sorted(B.items()):
  M=sum(int(k)*a for k,a in zip(p,A))-c*eye(A[0].shape[0],dtype=np.int64,format='csr')
  for sector,M in reduce(ne,M):
   assert np.array_equal(M,M.T)
   R=np.rint(np.linalg.cholesky(M.astype(float)-np.eye(len(M))*60)*S).astype(np.int64)
   assert int(np.max(abs(R)))**2*len(R)<2**63
   rowmax=int(np.max(np.sum(R*R,axis=1)));assert rowmax<2**53
   Q=R.astype(float)@R.astype(float).T
   assert np.array_equal(Q,np.rint(Q)) and np.max(abs(Q))<2**53
   assert int(np.max(abs(M)))*S**2+rowmax<2**63
   D=M*S**2-Q.astype(np.int64)
   assert np.array_equal(D,D.T) and int(np.max(abs(D)))*len(D)*2<2**63
   margin=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)))
   assert margin>0,(ne,sector,margin)
   margins.append((ne,sector,len(M),rowmax,margin))
 print(margins)
 return Fraction(1,5)*(Fraction(c,q)+4*Fraction(int(p[6]+p[7]),q))
def coverage():
 q=100000;p=[12821,177491,74922,159844,11726,988274,5863,494137]
 sites=list(product(range(8),repeat=2));cov=Counter();ucov=Counter();mcov=Counter()
 edges=[(y,y+4,0 if y in (0,3) else 1) for y in range(4)]+[(x*4+y,x*4+y+1,2 if y in (0,2) else 3) for x in range(2) for y in range(3)]
 all_edges={tuple(sorted((v,((v[0]+a)%8,(v[1]+b)%8)))) for v in sites for a,b in [(1,0),(0,1)]}
 for x,y in sites:
  for swap in [False,True]:
   def site(k):
    a,b=divmod(k,4)
    if swap:a,b=b,a
    return (x+a)%8,(y+b)%8
   for a,b,i in edges:cov[tuple(sorted((site(a),site(b))))]+=p[i]
   for k in range(8):
    t=0 if k%4 in (0,3) else 1
    ucov[site(k)]+=p[4+t];mcov[site(k)]+=p[6+t]
 assert cov=={e:10*q for e in all_edges}
 assert ucov=={i:80*q for i in sites}
 assert mcov=={i:8*(p[6]+p[7]) for i in sites}
if __name__=="__main__":
 coverage()
 print(cert())

