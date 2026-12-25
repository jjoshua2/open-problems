import numpy as np,sys,json,itertools,time
from collections import defaultdict
from scipy.sparse import coo_matrix,diags,csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
from math import lcm
from fractions import Fraction as F
old=json.load(sys.stdin)
L=4;M=16;coords=[(i%4,i//4) for i in range(M)]
def symmap(x,y,g):
 if g&1:x=3-x
 if g&2:y=3-y
 if g&4:x,y=y,x
 return x+4*y
perms=[[symmap(x,y,g)for x,y in coords]for g in range(8)]
def orbit(t):
 # t=(type,hop tuple sorted or (),density tuple sorted)
 kind,h,z=t
 return tuple(sorted(set((kind,tuple(sorted(p[i]for i in h)),tuple(sorted(p[i]for i in z)))for p in perms)))
def transkey(t):
 # normalize translation under all D4 orientations. Torus actual coverage checked separately later.
 out=[]
 for kind,h,z in orbit(t):
  p=h+z;u=min(coords[i][0]for i in p);v=min(coords[i][1]for i in p)
  a=tuple(sorted((coords[i][0]-u,coords[i][1]-v) for i in h));b=tuple(sorted((coords[i][0]-u,coords[i][1]-v) for i in z))
  out.append((kind,a,b))
 return min(out)
edges=[(i,j)for i,j in itertools.combinations(range(M),2)if sum(abs(a-b)for a,b in zip(coords[i],coords[j]))==1];Q=len(edges)
terms=set()
for e in edges:terms.add(('K',e,()))
for p in itertools.combinations(range(M),2):terms.add(('Z',(),p))
# connected tetrominoes plus rectangular 2x2 and compact disconnected 2x3
for p in itertools.combinations(range(M),4):
 x=[coords[i][0]for i in p];y=[coords[i][1]for i in p]
 if (max(x)-min(x)+1)*(max(y)-min(y)+1)<=6 or max(x)-min(x)+max(y)-min(y)<=3:terms.add(('Z',(),p))
 for e in itertools.combinations(p,2):
  if e not in edges:continue
  z=tuple(i for i in p if i not in e)
  if (max(x)-min(x)+1)*(max(y)-min(y)+1)<=6:terms.add(('K',e,z))
groups=defaultdict(set)
for t in terms:groups[transkey(t)].add(orbit(t))
basis=[]
for k,ss in sorted(groups.items()):
 ss=sorted(ss)
 for a in ss[:-1]:basis.append((a,ss[-1]))
print('terms',len(terms),'groups',len(groups),'gauge',len(basis),flush=True)
# reduce candidate gauge list to physically important terms by gradient screening at old witness.
def matrix_for(n):
 st=np.array([sum(1<<i for i in p)for p in itertools.combinations(range(M),n)],np.int64)
 loc={int(s):i for i,s in enumerate(st)}
 zz=np.array([2*((st>>i)&1)-1 for i in range(M)],dtype=np.int64)
 cache={}
 def mat(t):
  if t in cache:return cache[t]
  kind,h,z=t;d=np.prod(zz[list(z)],axis=0) if z else np.ones(len(st),np.int64)
  if kind=='Z':A=diags(d,format='csr')
  else:
   i,j=h;cs=np.flatnonzero(((st>>i)^(st>>j))&1)
   rs=np.array([loc[int(st[c])^((1<<i)|(1<<j))]for c in cs])
   mask=((1<<j)-(1<<(i+1)))
   vv=np.array([-(-1)**((int(st[c])&mask).bit_count())for c in cs])*d[cs]
   A=coo_matrix((vv,(rs,cs)),shape=(len(st),len(st))).tocsr()
  cache[t]=A;return A
 def orb(a):
  return sum((mat(t)for t in a),csr_matrix((len(st),len(st))))/len(a)
 G=[orb(a)-orb(b)for a,b in basis]
 H=sum((mat(('K',e,()))for e in edges),csr_matrix((len(st),len(st))))
 base=[]
 for w in old:
  A=sum((v/(4*w['q'])*mat((k,tuple(h),tuple(z)))for k,h,z,v in w['coeff']),csr_matrix(H.shape))
  base.append(A.tocsr())
 return H,G,base
active=[6,7,8];dat={n:matrix_for(n)for n in active};print('matrices done',flush=True)
Kfree=-.791053391
for l,w in enumerate(old):
 if False:continue
 V=float(F(w['V']));W=float(F(w['W']));alpha=w['alpha']/w['q'];vec={}
 gr=[]
 for n,(H,G,B) in dat.items():
  e,v=eigsh(B[l],k=1,which='SA',tol=1e-9);v=v[:,0];vec[n]=v;gr.append((e[0],np.array([v@(g@v)for g in G])))
 print('V',V,'base',[(e,2*e/Q+(1-alpha)*Kfree+V/2+W/8)for e,g in gr],flush=True)
 # select all old-variable gauges, plus highest 24 quartic gradients
 ids=[i for i,(a,b)in enumerate(basis)if len(a[0][1])+len(a[0][2])==2]
 score=np.max(np.abs([g for e,g in gr]),axis=0)
 extra=sorted((i for i in range(len(basis))if i not in ids),key=lambda i:-score[i])[:24];ids+=extra
 print('selected',len(ids),'quartic grad',score[extra[:4]],flush=True)
 def fg(x):
  vals=[];gs=[]
  for n,(H,G,B) in dat.items():
   A=B[l]+x[0]*H
   for c,i in zip(x[1:],ids):
    if c:A=A+c*G[i]
   ev,vs=eigsh(A,k=3,which='SA',v0=vec[n]+1e-3*np.random.default_rng(n).normal(size=len(vec[n])),tol=1e-8);vec[n]=vs[:,0]
   for lev,v in zip(ev,vs.T):
    vals.append(lev);gs.append(np.array([v@(H@v),*(v@(G[i]@v)for i in ids)]))
  lo=min(vals);wt=np.exp(-(np.array(vals)-lo)/.003);val=lo-.003*np.log(wt.sum());wt/=wt.sum()
  g=2/Q*(np.array(gs).T@wt);g[0]-=Kfree
  lb=2*val/Q+(1-alpha-x[0])*Kfree+V/2+W/8
  return -lb,-g
 x=np.zeros(len(ids)+1)
 r=minimize(fg,x,jac=True,method='L-BFGS-B',bounds=[(-alpha,1-alpha)]+[(-5,5)]*len(ids),options={'maxiter':20,'ftol':1e-10,'gtol':1e-6,'maxls':20})
 print('OPT',V,-r.fun,r.nit,r.success,flush=True)
 # local integer A=4qH. Existing K and Z weights exact old. Round new per term preserving total gauge exactly.
 q=w['q'];alpha_new=round((alpha+r.x[0])*q);c=defaultdict(int)
 for k,h,z,v in w['coeff']:c[k,tuple(h),tuple(z)]+=v
 for e in edges:c['K',e,()]+=4*(alpha_new-w['alpha'])
 for x,i in zip(r.x[1:],ids):
  a,b=basis[i];ll=lcm(len(a),len(b));v=round(x*4*q/ll)*ll
  for t in a:c[t]+=v//len(a)
  for t in b:c[t]-=v//len(b)
 out={'V':w['V'],'W':w['W'],'q':q,'alpha':alpha_new,'Q':Q,'coeff':[[k,list(h),list(z),v]for (k,h,z),v in sorted(c.items())if v],'opt':-r.fun}
 print('WITNESS',json.dumps(out),flush=True)
