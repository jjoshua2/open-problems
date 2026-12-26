import numpy as np,itertools as it,json,time
from collections import defaultdict
from scipy.sparse import coo_matrix,csr_matrix,diags
from scipy.linalg import eigh
from scipy.optimize import minimize
from fractions import Fraction as F
from math import lcm
X=Y=3;M=X*Y;L=6;N=36;rho=13/36;coords=[(i%X,i//X)for i in range(M)]
E=[(i,j)for i,j in it.combinations(range(M),2)if sum(abs(a-b)for a,b in zip(coords[i],coords[j]))==1];Q=len(E)
def sym(i,g):
 x,y=coords[i]
 if g&1:x=X-1-x
 if g&2:y=Y-1-y
 if g&4:x,y=y,x
 return x+X*y
Glocal=range(8)if X==Y else range(4)
def orb(t):
 k,h,z=t
 return tuple(sorted(set((k,tuple(sorted(sym(i,g)for i in h)),tuple(sorted(sym(i,g)for i in z)))for g in Glocal)))
def key(t):
 k,h,z=t
 def trans(x,y,g):
  if g&1:x=-x
  if g&2:y=-y
  if g&4:x,y=y,x
  return x,y
 vals=[]
 for g in range(8):
  a=[trans(*coords[i],g)for i in h];b=[trans(*coords[i],g)for i in z];r=a+b;u=min(x for x,y in r);v=min(y for x,y in r)
  vals.append((k,tuple(sorted((x-u,y-v)for x,y in a)),tuple(sorted((x-u,y-v)for x,y in b))))
 return min(vals)
terms=set(('D',(),(i,))for i in range(M))
terms.update(('D',(),p)for p in it.combinations(range(M),2))
terms.update(('D',(),p)for p in it.combinations(range(M),3)if (max(coords[i][0]for i in p)-min(coords[i][0]for i in p)+1)*(max(coords[i][1]for i in p)-min(coords[i][1]for i in p)+1)<=6)
terms.update(('K',e,())for e in E)
for e in E:
 for z in it.combinations([i for i in range(M)if i not in e],1):terms.add(('K',e,z))
groups=defaultdict(set)
for t in terms:groups[key(t)].add(orb(t))
basis=[]
for k,ss in sorted(groups.items()):
 ss=sorted(ss)
 for a in ss[:-1]:basis.append((a,ss[-1]))
TYPES=[(0,1),(0,2),(1,1),(1,2),(2,2)]
def dtype(e):
 a,b=e;return tuple(sorted(abs(coords[a][i]-coords[b][i])for i in (0,1)))
Tedges=[[e for e in it.combinations(range(M),2)if dtype(e)==t]for t in TYPES]
def bspec(t):
 a,b=t;sh=set((sx*i,sy*j)for i,j in {(a,b),(b,a)}for sx in (-1,1)for sy in(-1,1))
 return np.array([-sum(np.cos(2*np.pi*(x*i+y*j)/L)for i,j in sh)for x,y in it.product(range(L),repeat=2)])
spec=np.array([bspec(t)for t in TYPES])
def setup(n):
 st=[sum(1<<i for i in p)for p in it.combinations(range(M),n)];loc={s:i for i,s in enumerate(st)};d=len(st)
 K={}
 for i,j in it.combinations(range(M),2):
  mat=np.zeros((d,d));mask=(1<<j)-(1<<(i+1))
  for c,s in enumerate(st):
   if ((s>>i)^(s>>j))&1:mat[loc[s^((1<<i)|(1<<j))],c]=-(-1)**((s&mask).bit_count())
  K[i,j]=mat
 Z=np.array([[(s>>i)&1 for s in st]for i in range(M)]);cache={}
 def mat(t):
  if t in cache:return cache[t]
  k,h,z=t;d=np.prod(Z[list(z)],axis=0)if z else np.ones(len(st))
  m=np.diag(d)if k=='D' else K[h]*d[None,:];cache[t]=m;return m
 def avg(o):return sum(mat(t)for t in o)/len(o)
 G=np.array([avg(a)-avg(b)for a,b in basis])
 H=sum(mat(('D',(),e))for e in E)
 B=np.array([sum(K[e]for e in es)*(Q*(1 if t[0]==0 or t[0]==t[1]else 2)/len(es))for t,es in zip(TYPES,Tedges)])
 return H,B,G,n-M*rho
dat=[setup(n)for n in range(M+1)]
print('PATCH',X,Y,'gauges',len(basis),flush=True)
for V in [1,10]:
 def evaluate(x,ids,tau):
  es=[];gs=[]
  for H,B,G,n in dat:
   A=V*H+np.tensordot(x[:5],B,axes=1)+x[5]*n*np.eye(len(H))+np.tensordot(x[6:],G[ids],axes=1) if len(ids)else V*H+np.tensordot(x[:5],B,axes=1)+x[5]*n*np.eye(len(H))
   ev,v=eigh(A,subset_by_index=[0,0]);v=v[:,0];es.append(ev[0]);gs.append(np.r_[np.einsum('i,kij,j->k',v,B,v),n,np.einsum('i,kij,j->k',v,G,v)[ids]])
  lo=min(es);p=np.exp(-(np.array(es)-lo)/tau);val=lo-tau*np.log(p.sum());p/=p.sum()
  free=np.array([1.,0,0,0,0])-x[:5];fs=free@spec;ind=np.argsort(fs)[:13];ef=fs[ind].sum()/N
  g=2/Q*(p@np.array(gs));g[:5]-=spec[:,ind].sum(axis=1)/N
  return -(2*val/Q+ef),-g
 # initial choose chemical potential around density
 x=np.r_[.7,np.zeros(4),-min(V,2)]
 # select gauge gradients at initialized min; then all cheap prior directions via groups
 if len(basis)<=100:ids=np.arange(len(basis))
 else:ids=np.arange(0,len(basis))[:100]
 xx=np.r_[x,np.zeros(len(ids))]
 bounds=[(-.4,1.4)]+[(-.6,.6)]*4+[(-10,4)]+[(-max(2,V),max(2,V))]*len(ids)
 step=0
 def fg(z):
  global step;step+=1
  val,g=evaluate(z,ids,.002)
  if step%20==0:print('PROBE',V,step,-val,z[:6].tolist(),flush=True)
  return val,g
 r=minimize(fg,xx,jac=True,method='L-BFGS-B',bounds=bounds,options={'maxiter':90,'maxls':20,'ftol':1e-11})
 print('BEST',V,-r.fun,r.nit,r.success,r.x[:6].tolist(),flush=True)
 q=100000;C=defaultdict(int)
 for e in E:C['D',(),e]+=V*q
 for typ,es,v in zip(TYPES,Tedges,r.x[:5]):
  mult=1 if typ[0]==0 or typ[0]==typ[1]else 2
  a=round(v*q*Q*mult/len(es))
  for e in es:C['K',e,()]+=a
 mu=round(r.x[5]*q)
 for i in range(M):C['D',(),(i,)]+=mu
 for a,i in zip(r.x[6:],ids):
  o,p=basis[i];l=lcm(len(o),len(p));v=round(a*q/l)*l
  for t in o:C[t]+=v//len(o)
  for t in p:C[t]-=v//len(p)
 print('WITNESS',json.dumps(dict(X=X,Y=Y,V=V,q=q,mu=mu,coeff=[[k,list(h),list(z),v]for (k,h,z),v in sorted(C.items())if v])),flush=True)
