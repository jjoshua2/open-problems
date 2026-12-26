import sys,os,json
from itertools import product,combinations
from collections import Counter
from math import lcm,gcd
from fractions import Fraction as F
import sympy as sp
import numpy as np
sys.path.insert(0,"qmbl_tj_gauges")
import screen as sc
from screen import *
Lx,Ly=map(int,sys.argv[1:3])
C=Counter();patches=[]
for x,y in product(range(-2,Lx),range(-2,Ly)):
 R=sorted(set(a+x for a,b in pos if 0<=a+x<Lx));Q=sorted(set(b+y for a,b in pos if 0<=b+y<Ly))
 assert len(R)>0 and len(Q)>0
 if len(R)<=len(Q):a,b=len(R),len(Q);at={3*i+j:(u,v)for i,u in enumerate(R)for j,v in enumerate(Q)}
 else:a,b=len(Q),len(R);at={3*i+j:(u,v)for i,v in enumerate(Q)for j,u in enumerate(R)}
 shape=(a,b);C[shape]+=1;patches.append((shape,at))
S=sorted(C)
def orbit(shape,pair):
 a,b=shape
 funcs=[lambda x,y:(x,y),lambda x,y:(a-1-x,y),lambda x,y:(x,b-1-y),lambda x,y:(a-1-x,b-1-y)]
 R=set()
 for f in funcs:
  q=tuple(sorted(3*f(*divmod(i,3))[0]+f(*divmod(i,3))[1]for i in pair));R.add(q)
  if a==b:R.add(tuple(sorted(3*(j%3)+j//3 for j in q)))
 return min(R)
def supports(shape,k):
 a,b=shape;active=[3*i+j for i in range(a)for j in range(b)]
 if k==1:rr=[(i,)for i in active]
 else:rr=[(i,j)for i,j in combinations(active,2)if dist(i,j)==(0,1)]
 G={}
 for v in rr:G.setdefault(orbit(shape,v),[]).append(v)
 return list(G.values())
def ker(k):
 vars=[(s,t)for s in S for t in supports(s,k)]
 cols=[]
 for s,t in vars:
  col=Counter()
  for shape,at in patches:
   if shape==s:col.update(tuple(sorted(at[i]for i in u))for u in t)
  cols.append(col)
 rs=sorted(set().union(*(set(c)for c in cols)));A=sp.Matrix([[c[r]for c in cols]for r in rs]);null=[]
 for v in A.nullspace():
  z=lcm(*(int(q.q)for q in v));w=[int(q*z)for q in v];d=gcd(*w);w=[q//d for q in w];assert all(t==0 for t in A*sp.Matrix(w));null.append(w)
 print('kernel',k,A.shape,A.rank(),len(null),flush=True)
 return vars,null
Z=[]
for k,ops in [(1,['H']),(2,['K','X','HH'])]:
 vars,N=ker(k)
 for i,w in enumerate(N):
  for op in ops:
   L={s:[]for s in S}
   for g,(shape,ts)in zip(w,vars):
    if g:
     for t in ts:L[shape].append((g,op,t[0],t[-1],()))
   Z.append((f'clip{op}{i}',L))
print('extra null',len(Z))
J=.4;density=.125;mode='full';S=sorted(C);M=len(S);V=Lx*Ly;common=G.copy();names=names+[n for n,_ in Z]
B={};meta=[]
for j,(a,b)in enumerate(S):
 active=tuple(3*x+y for x in range(a)for y in range(b))
 sc.G=common+[L[(a,b)]for n,L in Z]
 for h in range(len(active)+1):B[j,h]=build(h,active);meta.append((j,h))
# only exact independent gauges (base, simple/full)
allow=list(range(len(names))) if mode=='full' else (list(range(13))if mode=='simple'else list(range(11)))
print('shapes',C,'dims',[B[k][0].shape[0]for k in meta],flush=True)
# r=0 fixed to isolate gauged cluster absent hole kinetic reserve, because P best r=0
rng=np.random.default_rng(123);start={k:rng.standard_normal(B[k][0].shape[0])for k in meta};cache={}
def ev(p):
 key=tuple(p[:-M])
 if cache.get('key')==key:return cache['res']
 E=[];D=[]
 for k in meta:
  j,h=k;K,X,T=B[k];A=K+(J/4)*X+sum(p[l+1]*T[i]for l,i in enumerate(allow))
  if A.shape[0]==1:l=A[0,0];v=np.ones(1)
  else:l,v=eigsh(A,k=1,which='SA',v0=start[k],tol=2e-8,ncv=24,maxiter=5000);l=l[0];v=v[:,0];start[k]=v+1e-3*rng.standard_normal(len(v))
  E.append(l-p[0]*h);D.append([-h,*[float(v@(T[i]@v))for i in allow]])
 R=np.zeros((len(meta),M))
 for i,(j,h)in enumerate(meta):R[i,j]=-1
 res=(np.array(E),np.c_[D,R]);cache.update(key=key,res=res);return res
weights=np.array([C[s]for s in S])/(6*V)
def fun(p):return -(p[-M:]@weights+p[0]*1.5*density)
def jac(p):r=np.zeros_like(p);r[0]=-1.5*density;r[-M:]=-weights;return r
def con(p):return ev(p)[0]-np.array([p[-M+j]for j,h in meta])
def clip(p):
 q=p.copy();E,_=ev(p)
 for j in range(M):q[-M+j]=min(E[i]for i,(j0,h)in enumerate(meta)if j==j0)
 return q
p=np.zeros(len(allow)+1+M);prior=json.load(open('qmbl_tj_gauges/proposal_open_8x8_0.4_0.125_full.json' if Lx<10 else 'qmbl_tj_gauges/proposal_open_12x12_0.4_0.125_full.json'));p[0]=prior['mu'];p[1:-M]=[prior['weights'].get(names[i],0)for i in allow];p=clip(p)
print('warm',-fun(p),flush=True)
best=[-1e9,None];cnt=[0]
def cb(p):
 cnt[0]+=1;q=clip(p);z=-fun(q)
 if z>best[0]:
  best[:]=[z,q.copy()];pass
 if cnt[0]%5==0:print(cnt[0],z,'best',best[0],flush=True)
cb(p)
res=minimize(fun,p,jac=jac,constraints=[{'type':'ineq','fun':con,'jac':lambda p:ev(p)[1]}],method='SLSQP',bounds=[(-8,8)]+[(-2,2)]*len(allow)+[(None,None)]*M,callback=cb,options={'maxiter':75,'ftol':1e-9})
cb(res.x);print(res.message,'best',best[0],flush=True)

p=clip(best[1]);E,_=ev(p)
print('RESULT',json.dumps(dict(J=J,Lx=Lx,Ly=Ly,r=0,mu=p[0],weights={names[i]:p[k+1]for k,i in enumerate(allow)},floor=-fun(p),shape_E={str(s):float(p[-M+j])for j,s in enumerate(S)},extra=[(n,{str(s):t for s,t in L.items()})for n,L in Z])),flush=True)
