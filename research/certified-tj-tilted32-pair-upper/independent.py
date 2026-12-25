"""Independent no-CRT full 16-site exact amplitude contraction, including h2 Krylov."""
from itertools import combinations,product
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
from flint import fmpz_mat
from math import isqrt
import numpy as np,json,sys
import pair as P
assert __debug__
def wrap(x,y):
 a,b=divmod(y,4);return ((x-4*a)%8,b)
V=set(product(range(8),range(4)));edge={}
for c,offs in[(40,((1,0),(0,1))),(12,((1,1),(1,-1))),(-8,((2,0),(0,2)))]:
 es={tuple(sorted((p,wrap(p[0]+a,p[1]+b))))for p in V for a,b in offs}
 assert len(es)==64 and not(es&set(edge));edge.update({e:c for e in es})
nn={e for e,c in edge.items()if c==40}
tiles=[tuple((x+a,y)for a,y in product(range(2),range(4)))for x in range(0,8,2)]
def paircoords(k):return tiles[2*k]+tiles[2*k+1]
def terms(tile):
 out=[]
 for i,j in combinations(range(len(tile)),2):
  e=tuple(sorted((tile[i],tile[j])))
  if e in edge:out.append(('K',i,j,edge[e]))
  if e in nn:out.append(('X',i,j,3))
 return sorted(out)
Tloc=terms(tiles[0]);Tpair=terms(paircoords(0));assert Tloc==P.Tloc and Tpair==terms(paircoords(1))
assert sorted(P.Tp)==sorted((op,i,j-8,g)for op,i,j,g in Tpair if i<8<=j)
print('independent geometry signed local/pair edges',Counter((t,g)for t,i,j,g in Tpair),flush=True)
@lru_cache(None)
def basis(s):
 u,d=s
 if u<0 or d<0 or u+d>8:return ()
 return tuple(sum(1<<(2*i+(i not in a))for i in o)for o in combinations(range(8),u+d)for a in combinations(o,u))
def delta(s,c):
 u,d=s
 if c[0]=='s':return(u+c[2],d-c[2])
 if c[0]=='c':return(u+c[3],d)if c[2]==0 else(u,d+c[3])
 return s
def apply(w,s,code):
 t,i=code[:2];up=(w>>(2*i))&1;dn=(w>>(2*i+1))&1
 if t=='n':return w,up+dn
 if t=='z':return w,up-dn
 if t=='s':
  if up-dn!=-code[2]:return w,0
  return w^(3<<(2*i)),1
 bit=1<<(2*i+code[2]);create=code[3]>0
 if bool(w&bit)==create:return w,0
 return w^bit,(-1)**((w&(bit-1)).bit_count())
def opvec(s,v,c):
 bs=basis(s);dest=basis(delta(s,c));idx={w:i for i,w in enumerate(dest)};a=np.zeros(len(dest),np.int64)
 for w,x in zip(bs,v):
  y,sg=apply(w,s,c)
  if sg and y in idx:a[idx[y]]+=int(x)*sg
 return a
def Hvec(s,v):
 B=basis(s);idx={w:i for i,w in enumerate(B)};a=np.zeros(len(B),np.int64)
 for k,w in enumerate(B):
  if not v[k]:continue
  x=int(v[k]);n=[((w>>(2*i))&1)+((w>>(2*i+1))&1)for i in range(8)];z=[((w>>(2*i))&1)-((w>>(2*i+1))&1)for i in range(8)]
  for op,i,j,g in Tloc:
   if op=='K' and n[i]!=n[j]:
    u,b=(i,j)if n[j]else(j,i);sp=int(z[b]<0);m=2*b+sp;t=2*u+sp;lo,hi=sorted((m,t));sg=(-1)**((w&((1<<hi)-(1<<(lo+1)))).bit_count());y=w^(1<<m)^(1<<t);a[idx[y]]-=g*sg*x
   elif op=='X':
    a[k]+=g*(z[i]*z[j]-n[i]*n[j])*x
    if z[i]*z[j]==-1:a[idx[w^(3<<(2*i))^(3<<(2*j))]]+=2*g*x
 return a
bases=json.load(open('bases.json'))
def stored(s):
 key=','.join(map(str,s));a=np.array(bases[key],np.int64);assert len(a)==len(basis(s))and max(abs(a))<=100000
 return a
codes=[(t,i)for t in('n','z')for i in range(8)]+[('s',i,d)for i,d in product(range(8),(-1,1))]+[('c',i,sp,d)for i,sp,d in product(range(8),range(2),(-1,1))]
@lru_cache(None)
def factors(s,mode):
 out=[];seen=set()
 def add(v):
  m=int(max(abs(v),default=0))
  if not m:return
  v=np.array([((-1 if a<0 else 1)*((abs(int(a))*100000+m//2)//m))for a in v],np.int64)
  if v[np.flatnonzero(v)[0]]<0:v=-v
  k=tuple(int(a)for a in v)
  if k not in seen:seen.add(k);out.append(v)
 add(stored(s))
 for code in codes:
  inv=code if code[0]in('n','z')else(*code[:-1],-code[-1]);src=delta(s,inv)
  if basis(src):add(opvec(src,stored(src),code))
 if mode=='krylov':
  for v in out[:]:add(Hvec(s,v))
 A=np.array(out,np.int64);assert np.array_equal(A,P.factors(s,mode));return A
def fm(X):return fmpz_mat(X.shape[0],X.shape[1],[int(x)for x in X.flat])
def get_pair(H,mode):
 data=json.load(open(f'pair_{H}_{mode}.json'));want=json.load(open(f'certified_pair_{H}_{mode}.json'))
 words=[];vals=[];nbound=0
 for z in data['sectors']:
  s,t=tuple(z['s']),tuple(z['t']);A=factors(s,mode);B=factors(t,mode);C=np.array(z['q'],np.int64)
  # Full no-CRT exact integer amplitudes in physical Fock basis (not projected metric).
  X=(fm(A).transpose()*fm(C))*fm(B)
  av=np.array(basis(s),dtype=np.int64);bv=np.array(basis(t),dtype=np.int64)
  w=(av[:,None]|(bv[None,:]<<16)).ravel();v=np.array([int(x)for x in X.entries()],dtype=object)
  a=isqrt(max(sum(int(x)*int(x)for x in y)for y in A))+1;b=isqrt(max(sum(int(x)*int(x)for x in y)for y in B))+1
  nbound+=sum(abs(int(x))for x in C.flat)*a*b
  keep=v!=0;words.extend(w[keep]);vals.extend(v[keep])
 W=np.array(words,dtype=np.int64);Q=np.array(vals,dtype=object);i=np.argsort(W);W=W[i];Q=Q[i];assert np.all(W[1:]>W[:-1])
 up=(W[:,None]>>np.arange(0,32,2))&1;dn=(W[:,None]>>np.arange(1,32,2))&1;n=up+dn;z=up-dn
 assert np.max(n)<=1 and np.all(n.sum(axis=1)==16-H)and np.all(z.sum(axis=1)==(16-H)%2)
 q2=Q*Q;norm=sum(q2);assert norm==int(want['N']) and 0<norm<=nbound**2
 N=[sum(q2*n[:,i])for i in range(16)];Z=[sum(q2*z[:,i])for i in range(16)]
 def cross(mask,dest,coeff):
  inds=np.flatnonzero(mask);ww=dest[inds];j=np.searchsorted(W,ww);valid=j<len(W);inds=inds[valid];j=j[valid];ww=ww[valid];valid=W[j]==ww;inds=inds[valid];j=j[valid]
  return sum(Q[inds]*Q[j]*coeff[inds])
 E=0
 for op,i,j,g in Tpair:
  if op=='X':
   E+=g*sum(q2*(z[:,i]*z[:,j]-n[:,i]*n[:,j]))
   mask=z[:,i]*z[:,j]==-1;dest=W^(3<<(2*i))^(3<<(2*j));E+=2*g*cross(mask,dest,np.ones(len(W),dtype=np.int64))
  else:
   for spin,occ in [(0,up),(1,dn)]:
    mask=((n[:,i]==0)&(occ[:,j]==1))|((n[:,j]==0)&(occ[:,i]==1));a,b=2*i+spin,2*j+spin;lo,hi=sorted((a,b))
    # parity of between-mode population, direct occupation words (not apply()).
    sg=1-2*(np.bitwise_count(W&((1<<hi)-(1<<(lo+1))))&1).astype(np.int64)
    dest=W^(1<<a)^(1<<b);E-=g*cross(mask,dest,sg)
 assert F(E,40*norm)==F(want['E']) and list(map(str,[F(x,norm)for x in N]))==want['n'] and list(map(str,[F(x,norm)for x in Z]))==want['z']
 bound=nbound**2*4*sum(abs(g)for _,_,_,g in Tpair);assert int(want['norm_bound'])==nbound and int(want['bound'])==bound and abs(E)<=bound
 ps=want['mod_primes'];assert len(set(ps))==len(ps)and all(p<2**19 and p>1 and all(p%d for d in range(2,isqrt(p)+1))for p in ps)
 import math
 assert math.prod(ps)==int(want['crt_product'])>2*bound
 # CRT frozen moments in source order N,E,nA,zA,nB,zB.
 expect=[norm,E,*N[:8],*Z[:8],*N[8:],*Z[8:]]
 assert list(map(int,want['moments']))==expect
 print('PASS alternate no-CRT full16 amplitude and signed energy/moments',H,mode,len(W),'Ndigits',len(str(norm)),flush=True)
 return want
for H,mode in [(0,'simple'),(1,'simple'),(2,'simple'),(2,'krylov')]:get_pair(H,mode)
print('PASS all four independent explicit contractions including Krylov h2, all CRT bounds')
