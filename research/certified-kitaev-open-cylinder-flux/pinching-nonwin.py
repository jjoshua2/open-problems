import numpy as np
from itertools import product
from collections import Counter
from fractions import Fraction as F
from math import isqrt
D=1<<18
def csqrt(x):
 y=np.ceil(np.sqrt(x.astype(float))).astype(np.int64)
 assert int(x.max(initial=0))<2**62
 while np.any(((y-1)*(y-1)>=x)&(y>0)):y-=((y-1)*(y-1)>=x)&(y>0)
 while np.any(y*y<x):y+=(y*y<x)
 assert np.all(y*y>=x) and np.all((y==0)|((y-1)*(y-1)<x))
 return y
def upper(B):
 a,b=B.shape[1:];n=min(a,b)
 U,s,V=np.linalg.svd(B.astype(float),full_matrices=False)
 u=np.rint(U*D).astype(np.int64);v=np.rint(V*D).astype(np.int64);q=np.maximum(0,np.rint(s*D)).astype(np.int64)
 assert np.max(np.abs(u))<=D and np.max(np.abs(v))<=D and np.max(q)<=3*D and n*3*D**3+D**3<2**63
 R=B*D**3-(u*q[:,None,:])@v
 r=(np.abs(R)+D**2-1)//D**2
 assert int(r.max())**2*a*b*n<2**62
 res=csqrt(n*np.sum(r*r,axis=(1,2)))
 un=csqrt(np.sum(u*u,axis=1));vn=csqrt(np.sum(v*v,axis=2))
 assert int(q.max())*int(un.max())*int(vn.max())*n+int(res.max())*D**2<2**63
 num=np.sum(q*un*vn,axis=1)+res*D**2
 return (num+D**2-1)//D**2
def graph(L,M,period):
 A=list(product(range(L),range(M)));index={a:i for i,a in enumerate(A)}
 E={}
 for i,(x,y)in enumerate(A):
  for dx,dy in ((0,0),(-1,0),(0,-1)):
   a,b=x+dx,y+dy
   if period:b%=M
   if (a,b)in index:E[i,index[a,b]]=1
 pla=[]
 for x,y in A:
  # A(x,y), A(x-1,y+1), A(x,y+1); B(x-1,y), B(x-1,y+1), B(x,y)
  ac=[(x,y),(x-1,y+1),(x,y+1)];bc=[(x-1,y),(x-1,y+1),(x,y)]
  if period:ac=[(a,b%M)for a,b in ac];bc=[(a,b%M)for a,b in bc]
  if all(c in index for c in ac+bc):
   ia=[index[c]for c in ac];ib=[index[c]for c in bc]
   pe=[(ia[t],ib[t])for t in range(3)]+[(ia[(t+1)%3],ib[t])for t in range(3)]
   assert all(e in E for e in pe)
   pla.append((tuple(sorted(ia)),pe))
 return A,index,E,pla
def local_matrix(L,M,period,P,E,pla):
 # use canonical translated coordinates relative to window, not absolute index; graphs encoded by rows' B adjacency.
 idx={i:k for k,i in enumerate(P)}
 Bset=sorted({j for i,j in E if i in idx}); bidx={j:k for k,j in enumerate(Bset)}
 # sort B by list of attached A indices; duplicate columns may occur only if same degree1.
 Bset.sort(key=lambda j:tuple(idx[i]for i,k in E if k==j and i in idx))
 bidx={j:k for k,j in enumerate(Bset)}
 ee=sorted((idx[i],bidx[j])for i,j in E if i in idx)
 pp=tuple(sorted(tuple(sorted((idx[i],bidx[j])for i,j in PE))for PA,PE in pla if all(i in idx for i in PA)))
 return (len(P),len(Bset),tuple(ee),pp)
cache={}
def local_check(key):
 if key in cache:return cache[key]
 a,b,E,pla=key
 parent=list(range(a+b))
 def root(i):
  while i!=parent[i]:i=parent[i]
  return i
 extra=[];tree=[]
 B0=np.zeros((a,b),dtype=np.int64)
 for i,j in E:
  B0[i,j]=1
  p,q=root(i),root(a+j)
  if p!=q:parent[p]=q;tree.append((i,j))
  else:extra.append((i,j))
 assert len(extra)==len(pla) and len(tree)==a+b-1,(a,b,len(extra),len(pla))
 tab=[0]*(len(pla)+1);counts=[0]*len(tab)
 for start in range(0,1<<len(extra),128):
  mask=np.arange(start,min(start+128,1<<len(extra)),dtype=np.int64)
  B=np.repeat(B0[None,:,:],len(mask),axis=0)
  for k,(i,j)in enumerate(extra):B[:,i,j]=1-2*((mask>>k)&1)
  U=upper(B)
  if pla:
   flux=np.stack([np.prod(B[:,tuple(i for i,j in pe),tuple(j for i,j in pe)],axis=1)for pe in pla],axis=1)
   nv=np.sum(flux<0,axis=1)
  else:nv=np.zeros(len(B),dtype=np.int64)
  for c in np.unique(nv):
   tab[int(c)]=max(tab[int(c)],int(max(U[nv==c])));counts[int(c)]+=int(np.sum(nv==c))
 assert counts[0]==1 and sum(counts)==1<<len(extra) and all(counts)
 CAP=max(tab)
 delta=min([F(CAP-tab[m],D*m)for m in range(1,len(tab))],default=F(0))
 cache[key]=(F(CAP,D),delta,len(extra),tuple(tab),tuple(counts))
 return cache[key]
def dual_lower(B):
 # exact bigint dual from rounded SVD factors, wide for all dimensions
 W,s,V=np.linalg.svd(B.astype(float),full_matrices=False)
 Q=1<<38
 U=np.rint(W*Q).astype(object);V=np.rint(V*Q).astype(object)
 U=np.vectorize(int,otypes=[object])(U);V=np.vectorize(int,otypes=[object])(V)
 a,b=B.shape;n=min(a,b)
 GU=U.T@U-Q**2*np.eye(n,dtype=object);GV=V@V.T-Q**2*np.eye(n,dtype=object)
 du=max(sum(abs(int(x))for x in row)for row in GU);dv=max(sum(abs(int(x))for x in row)for row in GV)
 return F(sum(int(x)for x in (B*(U@V)).ravel()),Q**2+du+dv)
def cover(L,M,period,w):
 A,index,E,pla=graph(L,M,period)
 n=L*M
 total=F(0);cov=Counter();pd=[F(0)for _ in pla];cnt=Counter();allkeys=set()
 for x in range(-w+1,L):
  for y in (range(M)if period else range(-w+1,M)):
   P=[]
   for dx,dy in product(range(w),repeat=2):
    a,b=x+dx,y+dy
    if period:b%=M
    if (a,b)in index:P.append(index[a,b])
   if not P:continue
   assert len(P)==len(set(P))
   cov.update(P)
   key=local_matrix(L,M,period,P,E,pla)
   cap,delta,r,tab,counts=local_check(key);total+=cap;cnt[r]+=1;allkeys.add(key)
   for i,(PA,PE)in enumerate(pla):
    if all(a in P for a in PA):pd[i]+=delta
 assert cov==Counter({i:w*w for i in range(n)})
 B=np.zeros((n,n),dtype=np.int64)
 for i,j in E:B[i,j]=1
 # Physical open/cylinder, choose dangling gauge parity; K sign no effect.
 low=dual_lower(B)
 floor=-total/(w*w);trial=-low
 pmin=min(pd)/(w*w)
 print("cover",L,M,period,w,"keys",len(allkeys),"rank count",dict(cnt),"floor",str(floor),float(floor),"upper",str(trial),float(trial),"flux min penalty",str(pmin),float(pmin),"vortex density cap",float((total/(w*w)-low)/pmin/len(pla))if pmin else "none","pla",len(pla),flush=True)
for L,M,period in [(7,7,False),(11,11,False),(6,6,True)]:
 cover(L,M,period,4)
