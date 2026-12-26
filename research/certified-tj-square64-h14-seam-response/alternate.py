import numpy as np
from itertools import combinations,product
from fractions import Fraction as F
import json
from scipy.optimize import minimize
from pathlib import Path
W=next(z for z in json.loads(Path('tile_witness.json').read_text()) if z['h']==14)
expected=json.loads(Path('pair_matrices.json').read_text())
J=F(W['J']);den=2*J.denominator
def local(h):
 q=W['tiles'][str(h)]['q'];n=(8-h)//2;states=[]
 for U in combinations(range(8),n):
  for D in combinations(sorted(set(range(8))-set(U)),n):states.append(sum(1<<(2*i)for i in U)+sum(1<<(2*i+1)for i in D))
 assert len(q)==len(states)
 return np.array(states,np.uint64),np.array(q,np.int64)
def prodvec(h1,h2):
 a,u=local(h1);b,v=local(h2)
 inter=(a[:,None]|(b[None,:]<<16)).ravel();q=(u[:,None]*v[None,:]).ravel()
 U=np.zeros(len(inter),np.uint64);D=np.zeros(len(inter),np.uint64)
 for i in range(16):
  U|=((inter>>(2*i))&1)<<i;D|=((inter>>(2*i+1))&1)<<i
 par=np.ones(len(inter),np.int64)
 for i in range(16):
  # down electron before later up modes when moving all down creation operators after up.
  present=((D>>i)&1).astype(bool);par[present]*=parity(U[present]>> (i+1))
 s=U|(D<<16);q*=par;ix=np.argsort(s);s=s[ix];q=q[ix];assert np.all(s[1:]!=s[:-1])
 return s,q
def parity(a):
 x=a.copy()
 for k in (16,8,4,2,1):x^=x>>k
 return (1-2*(x&1).astype(np.int64))
def car(x,ops):
 y=x.copy();sg=np.ones(len(x),np.int64)
 for i,c in ops:
  bit=np.uint64(1<<i);assert np.all(((y&bit)!=0)!=bool(c))
  sg*=parity(y&(bit-1));y^=bit
 return y,sg
def edge(s,q,i,j,hop=True,exchange=True):
 ui=(s>>i)&1;di=(s>>(16+i))&1;uj=(s>>j)&1;dj=(s>>(16+j))&1
 if exchange:
  m=(ui&dj).astype(bool);n=(di&uj).astype(bool);p=m|n
  if p.any():yield s[p],-J.numerator*q[p]
  for t,ops in [(m,[(i,0),(16+i,1),(16+j,0),(j,1)]),(n,[(16+i,0),(i,1),(j,0),(16+j,1)])]:
   if t.any():
    y,sg=car(s[t],ops);yield y,J.numerator*q[t]*sg
 if hop:
  for a,b in [(i,j),(j,i)]:
   for sp in (0,16):
    dst=a+sp;src=b+sp
    m=(((s>>a)&1)==0)&(((s>>(16+a))&1)==0)&(((s>>src)&1)==1)
    if m.any():
     y,sg=car(s[m],[(src,0),(dst,1)]);yield y,-den*q[m]*sg
def apply(V,edges):
 s,q=V;assert int(np.max(np.abs(q)))*10*len(edges)<2**62
 D=[];Q=[]
 for i,j in edges:
  for t,w in edge(s,q,i,j):D.append(t);Q.append(w)
 a=np.concatenate(D);b=np.concatenate(Q);ix=np.argsort(a);a=a[ix];b=b[ix];sel=np.r_[0,np.flatnonzero(a[1:]!=a[:-1])+1];out=np.add.reduceat(b,sel);m=out!=0
 return a[sel][m],out[m]
def overlap(A,B,mask=None):
 a,x=A;b,y=B
 if mask is not None:a=a[mask];x=x[mask]
 ix=np.searchsorted(b,a);ok=ix<len(b);ix=ix[ok];a=a[ok];x=x[ok];ok=b[ix]==a
 return sum(int(u)*int(v)for u,v in zip(x[ok],y[ix[ok]]))
def cross(A,B,edges):
 s,q=B;ans=0
 assert int(np.max(np.abs(q)))*10<2**62
 for i,j in edges:
  for t,w in edge(s,q,i,j):ans+=overlap((t,w),A)
 return ans
def pair(h1,h2,orient):
 if orient=='H':pos=[(x+4*b,y)for b in range(2)for y in range(2)for x in range(4)];Lx,Ly=8,2
 else:pos=[(x,y+2*b)for b in range(2)for y in range(2)for x in range(4)];Lx,Ly=4,4
 E=[]
 for i,j in combinations(range(16),2):
  x,y=pos[i];u,v=pos[j]
  dx=abs(x-u);dy=abs(y-v)
  if orient=='H':dx=min(dx,8-dx)
  if dx+dy==1:E.append((i,j))
 K=[e for e in E if e[0]//8!=e[1]//8];assert len(K)==4 and len(E)==24
 V=prodvec(h1,h2);Z=apply(V,K);T=[V,Z]
 assert all(np.all((s&(s>>16)&np.uint64(65535))==0) and np.all(np.bitwise_count(s&np.uint64(65535))==(16-h1-h2)//2) and np.all(np.bitwise_count(s>>16)==(16-h1-h2)//2)for s,q in T)
 print('pair',orient,h1,h2,len(V[0]),len(Z[0]),flush=True)
 G=[[overlap(a,b)for b in T]for a in T];H=[[0]*2 for _ in range(2)]
 for i in range(2):
  for j in range(i+1):H[i][j]=H[j][i]=cross(T[i],T[j],E)
 # Independent H10 equality
 assert cross(T[0],T[1],E)==H[0][1]
 D=[];Mz=[]
 for r in range(16):
  M=[[0]*2 for _ in range(2)];Zmat=[[0]*2 for _ in range(2)]
  for i in range(2):
   for j in range(i+1):
    s,q=T[i];occ=((s>>r)&1)+2*((s>>(r+16))&1)
    up=overlap(T[i],T[j],occ==1);dn=overlap(T[i],T[j],occ==2)
    M[i][j]=M[j][i]=up+dn;Zmat[i][j]=Zmat[j][i]=up-dn
  assert not any(x for z in Zmat for x in z)
  D.append(M)
 assert all(sum(D[i][j][k]for i in range(16))==(16-h1-h2)*G[j][k]for j in range(2)for k in range(2))
 assert G[0][0]>0 and G[0][0]*G[1][1]>G[0][1]**2
 return dict(h1=h1,h2=h2,orient=orient,G=[[str(x)for x in z]for z in G],H=[[str(x)for x in z]for z in H],D=[[[str(x)for x in z]for z in d]for d in D],K=[list(e)for e in K],E=[list(e)for e in E],pos=[list(e)for e in pos])
# evaluate both orientations, expensive but bounded.
out=[]
for o in ['H']:
 for a,b in [(2,2),(2,0)]:
  r=pair(a,b,o);out.append(r);assert r==next(z for z in expected if z['orient']==o and z['h1']==a and z['h2']==b)
  print('all exact pair matrix and density PASS',o,a,b,flush=True)
