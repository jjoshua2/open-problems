"""Discovery only. Exact verifier separately checks rounded weights."""
import os,sys,json,itertools
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix,csr_matrix,diags
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
from collections import defaultdict
X,Y=map(int,sys.argv[1:3]); M=X*Y; S=64; coords=list(itertools.product(range(Y),range(X)));ix={p:i for i,p in enumerate(coords)}
def orbit(i,j):
 a,b=coords[i],coords[j]
 imgs=[tuple(sorted((ix[(ya,xa)],ix[(yb,xb)]))) for fy,fx in itertools.product((0,1),repeat=2) for ya,xa,yb,xb in [(a[0] if not fy else Y-1-a[0],a[1] if not fx else X-1-a[1],b[0] if not fy else Y-1-b[0],b[1] if not fx else X-1-b[1])]]
 if X==Y:imgs += [tuple(sorted((ix[(coords[k][1],coords[k][0])],ix[(coords[l][1],coords[l][0])]))) for k,l in imgs[:]]
 return min(imgs)
groups=defaultdict(list)
for i,j in itertools.combinations(range(M),2):groups[orbit(i,j)].append((i,j))
def disp(e):
 a,b=(coords[i] for i in e);return tuple(sorted((abs(a[0]-b[0]),abs(a[1]-b[1]))))
nn=[g for g in groups.values() if disp(g[0])==(0,1)];long=[g for g in groups.values() if disp(g[0])!=(0,1) and max(disp(g[0]))<=2];edges=sum(nn,[]);Q=len(edges);print('shape',X,Y,'edges',Q,'nn groups',len(nn),'long groups',len(long),flush=True)
# local H centered in units of t; interaction uses (2n_i-1)(2n_j-1)/4
# gauge variables: weighted NN hopping and diagonal, independent longer-range pair redistribution
labels=[];basis=[]
def add(kind,items):
 b=items[-1]
 for a in items[:-1]:
  labels.append((kind,a,b))
  basis.append((kind,a,b))
add('hop',nn)
add('zz',nn)
for d in sorted(set(disp(g[0]) for g in long)):add('zz',[g for g in long if disp(g[0])==d])
print('gauge variables',len(basis),flush=True)
states={}; op={};vec={}
def mats(n):
 st=np.array([sum(1<<i for i in p) for p in itertools.combinations(range(M),n)],dtype=np.int64);loc={int(s):i for i,s in enumerate(st)};states[n]=st
 def one(g,kind):
  if kind=='zz':return diags(sum((2*((st>>i)&1)-1)*(2*((st>>j)&1)-1) for i,j in g).astype(float)/4,format='csr')
  rr=[];cc=[];vv=[]
  for i,j in g:
   mask=((1<<j)-(1<<(i+1)))
   for c,s in enumerate(st):
    if ((s>>i)^(s>>j))&1:
     rr.append(loc[int(s)^((1<<i)|(1<<j))]);cc.append(c);vv.append(-(-1)**((int(s)&mask).bit_count()))
  return coo_matrix((vv,(rr,cc)),shape=(len(st),len(st)),dtype=float).tocsr()
 H=one(edges,'hop');Z=one(edges,'zz')
 B=[one(a,k)/len(a)-one(b,k)/len(b) for k,a,b in basis]
 op[n]=[H,Z,*B];vec[n]=np.ones(len(st))/np.sqrt(len(st))
# Optimize all physically relevant sectors n<=M/2, particle-hole reflected others.
active=list(range(max(1,M//2-2),M//2+1))
for n in active:mats(n)
# exact rational lower free kinetic per site for 8x8 half-fill
from fractions import Fraction as F
c=[F(1),F(707107,10**6),F(0),-F(707106,10**6),F(-1),-F(707106,10**6),F(0),F(707107,10**6)]
K=float(sum(sorted(-2*(a+b) for a,b in itertools.product(c,repeat=2))[:32])/64)
for V in map(float,sys.argv[3:]):
 def fg(x):
  vals=[];grads=[]
  for n in active:
   H,Z,*B=op[n];A=x[0]*H+V*Z
   for a,b in zip(x[1:],B):
    if a!=0:A=A+a*b
   val,v=eigsh(A,k=1,which='SA',v0=vec[n],tol=2e-10);v=v[:,0];vec[n]=v
   vals.append(val[0]);grads.append([v@(H@v),*(v@(b@v) for b in B)])
  # smooth min, tiny temp aids degeneracies across sectors
  low=min(vals);p=np.exp(-(np.array(vals)-low)/.0001);p/=sum(p);val=low-.0001*np.log(sum(np.exp(-(np.array(vals)-low)/.0001)))
  g=np.array(grads).T@p*(2/Q);g[0]-=K
  lower=2*val/Q+(1-x[0])*K+V/2
  return -lower,-g
 x0=np.zeros(len(basis)+1);x0[0]=min(1,V/2)
 v0=-fg(x0)[0];print('V',V,'uniform',v0,flush=True)
 r=minimize(fg,x0,jac=True,method='L-BFGS-B',bounds=[(0,1)]+[(None,None)]*len(basis),options={'maxiter':150,'ftol':1e-10,'gtol':2e-6,'maxls':30})
 # Round per-edge coefficients with exact sum condition: integer weight increment per pair,
 # choose base denominator LCM of orbit sizes 2,4,8 etc and gauge rounded multiples.
 q=100000;alpha=round(r.x[0]*q);hop={e:alpha for e in edges};zz={e:round(V*q) for e in edges}
 from math import lcm
 for a,(kind,A,B) in zip(r.x[1:],basis):
  l=lcm(len(A),len(B));p=round(a*q/l)*l;d=hop if kind=='hop' else zz
  for g,s in [(A,1),(B,-1)]:
   for e in g:d[e]=d.get(e,0)+s*p//len(g)
 assert sum(hop.values())==Q*alpha
 assert sum(zz[e] for e in edges)==Q*round(V*q)
 assert all(sum(v for e,v in zz.items() if disp(e)==d)==0 for d in set(map(disp,zz))-{(0,1)})
 result={'X':X,'Y':Y,'V':int(V),'q':q,'alpha':alpha,'Q':Q,'hop':[[*e,w] for e,w in hop.items()],'zz':[[*e,w] for e,w in zz.items()],'uniform':v0,'opt':-r.fun,'success':bool(r.success),'iterations':int(r.nit)}
 Path(f'witness_{X}x{Y}_V{int(V)}.json').write_text(json.dumps(result,indent=2)+'\n');print('V',V,'OPT',-r.fun,'alpha',alpha,'iterations',r.nit,'success',r.success,flush=True)
