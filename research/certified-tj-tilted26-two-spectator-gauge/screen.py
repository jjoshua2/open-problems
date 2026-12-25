import numpy as np,itertools,json
from scipy.sparse import coo_matrix,csr_matrix,diags
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
from collections import defaultdict
from math import lcm
M=9;L=3;coords=[(i%3,i//3)for i in range(M)]
perms=[]
for g in range(8):
 p=[]
 for x,y in coords:
  if g&1:x=2-x
  if g&2:y=2-y
  if g&4:x,y=y,x
  p.append(x+3*y)
 perms.append(p)
def orbit(t):
 k,h,z=t;return tuple(sorted(set((k,tuple(sorted(p[i]for i in h)),tuple(sorted(p[i]for i in z)))for p in perms)))
def key(t):
 out=[]
 for k,h,z in orbit(t):
  x=min(coords[i][0]for i in h+z);y=min(coords[i][1]for i in h+z)
  out.append((k,tuple(sorted((coords[i][0]-x,coords[i][1]-y)for i in h)),tuple(sorted((coords[i][0]-x,coords[i][1]-y)for i in z))))
 return min(out)
edges=[(i,j)for i,j in itertools.combinations(range(M),2)if sum(abs(a-b)for a,b in zip(coords[i],coords[j]))==1]
terms=set()
for k in ('K','X'):
 for h in edges:
  terms.add((k,h,()))
  other=[i for i in range(M)if i not in h]
  for n in [1,2]:
   for z in itertools.combinations(other,n):
    # all marked triples and compact quartets only.
    x=[coords[i][0]for i in h+z];y=[coords[i][1]for i in h+z]
    if n==1 or (max(x)-min(x)+1)*(max(y)-min(y)+1)<=6:terms.add((k,h,z))
for n in [1,2,3,4]:
 for z in itertools.combinations(range(M),n):
  x=[coords[i][0]for i in z];y=[coords[i][1]for i in z]
  if n<=2 or (max(x)-min(x)+1)*(max(y)-min(y)+1)<=6:terms.add(('H',(),z))
groups=defaultdict(set)
for t in terms:groups[key(t)].add(orbit(t))
basis=[]
for kk,ss in sorted(groups.items()):
 ss=sorted(ss)
 for a in ss[:-1]:basis.append((a,ss[-1]))
print('terms',len(terms),'keys',len(groups),'gauges',len(basis),flush=True)
def build(hole):
 N=M-hole;nup=(N+1)//2;nd=N//2
 states=[]
 for occ in itertools.combinations(range(M),N):
  for up in itertools.combinations(occ,nup):
   o=sum(1<<i for i in occ);u=sum(1<<i for i in up);states.append((o,u))
 loc={s:i for i,s in enumerate(states)}
 occ=np.array([o for o,u in states],np.int64);up=np.array([u for o,u in states],np.int64)
 holes=np.array([1-((occ>>i)&1)for i in range(M)],np.int64)
 zspin=np.array([2*((up>>i)&1)-((occ>>i)&1)for i in range(M)],np.int64)
 cache={}
 def mat(t):
  if t in cache:return cache[t]
  k,h,z=t;d=np.prod(holes[list(z)],axis=0)if z else np.ones(len(occ),np.int64)
  if k=='H':A=diags(d,format='csr')
  else:
   i,j=h
   if k=='K':
    cs=np.flatnonzero((((occ>>i)^(occ>>j))&1)&(d>0));rr=[];vv=[]
    mask=((1<<j)-(1<<(i+1)))
    for c in cs:
     o,u=states[c];b=i if o>>i&1 else j;flip=(1<<i)|(1<<j)
     rr.append(loc[o^flip,u^flip if u>>b&1 else u]);vv.append(-(-1)**((o&mask).bit_count()))
    A=coo_matrix((vv,(rr,cs)),shape=(len(occ),len(occ))).tocsr()
   else:
    # X = 4 S dot S - n_i n_j, local antiparallel flip +2
    dd=(zspin[i]*zspin[j]-(1-holes[i])*(1-holes[j]))*d
    cs=np.flatnonzero((zspin[i]*zspin[j]==-1)&(d>0));rr=[loc[states[c][0],states[c][1]^((1<<i)|(1<<j))]for c in cs]
    A=coo_matrix((np.r_[2*np.ones(len(cs),np.int64),dd],(np.r_[rr,np.arange(len(occ))],np.r_[cs,np.arange(len(occ))])),shape=(len(occ),len(occ))).tocsr()
  cache[t]=A;return A
 n=len(states)
 def orb(a):return sum((mat(t)for t in a),csr_matrix((n,n),dtype=float))/len(a)
 B=[orb(a)-orb(b)for a,b in basis]
 K=sum((mat(('K',e,()))for e in edges),csr_matrix((n,n)))
 X=sum((mat(('X',e,()))for e in edges),csr_matrix((n,n)))
 return K,X,B
data={h:build(h)for h in range(10)}
print('all sectors sizes',[(h,d[0].shape[0])for h,d in data.items()],flush=True)
# Source J=1 and .8, high candidate potential; density fixed h/26.
for J,nh in [(1,2),(1,4),(.8,2),(.8,4),(.6,2),(.6,4)]:
 dens=nh/26
 # K and X/4 base. B contains K, X, H multiplied by spectator holes. Coefficients free.
 base={h:K+(J/4)*X for h,(K,X,B)in data.items()}
 vec={}
 lo=[];grad=[]
 for h,A in base.items():
  if A.shape[0]==1:e=float(A[0,0]);v=np.ones(1)
  else:e,v=eigsh(A,k=1,which='SA',tol=1e-9,v0=np.random.default_rng(h).normal(size=A.shape[0]));e=float(e[0]);v=v[:,0]
  vec[h]=v;lo.append(e);grad.append(np.array([v@(b@v)for b in data[h][2]]))
 # initial chemical potential supporting lower convex hull at mean local count.
 from scipy.optimize import minimize_scalar
 f=lambda mu: (min(e-mu*h for h,e in enumerate(lo))+9*mu*dens)/6
 mu=minimize_scalar(lambda x:-f(x),bounds=(-5,5),method='bounded').x
 # choose all 2/3-site gauge, plus high-gradient four-site. For primary new quartic merit include all relevant.
 ids=[i for i,(a,b)in enumerate(basis)if len(a[0][1])+len(a[0][2])<=3]
 score=np.max(np.abs(grad),axis=0);extra=sorted((i for i in range(len(basis))if i not in ids),key=lambda i:-score[i])[:36]
 print('baseline',J,nh,f(mu),'mu',mu,'old directions',len(ids),'new',len(extra),flush=True)
 def opt(ids,x0,it):
  def fun(x):
   vals=[];gs=[]
   for h in range(10):
    A=base[h].copy()
    for t,i in zip(x[1:],ids):
     if t:A=A+t*data[h][2][i]
    n=A.shape[0]
    if n==1:es=[float(A[0,0])];vs=[np.ones(1)]
    else:
     es,V=eigsh(A,k=min(2,n-1),which='SA',tol=1e-8,v0=vec[h]+1e-3*np.random.default_rng(h).normal(size=n));vec[h]=V[:,0];vs=V.T
    for e,v in zip(es,vs):
     vals.append(e-x[0]*h);gs.append([-h,*(v@(data[h][2][i]@v)for i in ids)])
   emin=min(vals);w=np.exp(-(np.array(vals)-emin)/.001);val=emin-.001*np.log(sum(w));w/=sum(w)
   g=np.array(gs).T@w;g[0]+=9*dens
   return -(val+9*dens*x[0])/6,-g/6
  return minimize(fun,x0,jac=True,method='L-BFGS-B',bounds=[(-5,5)]+[(-4,4)]*len(ids),options={'maxiter':it,'ftol':1e-10,'gtol':2e-6,'maxls':25})
 r=opt(ids,np.r_[mu,np.zeros(len(ids))],35)
 print('old OPT',J,nh,-r.fun,r.nit,r.success,flush=True)
 ii=ids+extra
 z=opt(ii,np.r_[r.x,np.zeros(len(extra))],60)
 print('quartic OPT',J,nh,-z.fun,z.nit,z.success,flush=True)
 q=100000;c=defaultdict(int)
 for e in edges:c['K',e,()]=4*q;c['X',e,()]=round(J*q)
 for x,i in zip(z.x[1:],ii):
  a,b=basis[i];ll=lcm(len(a),len(b));v=round(x*4*q/ll)*ll
  for t in a:c[t]+=v//len(a)
  for t in b:c[t]-=v//len(b)
 out={'J':str(J),'nh':nh,'q':q,'mu':round(z.x[0]*4*q),'coeff':[[k,list(h),list(s),v]for (k,h,s),v in sorted(c.items())if v],'opt':-z.fun,'old_opt':-r.fun}
 print('WITNESS',json.dumps(out),flush=True)
