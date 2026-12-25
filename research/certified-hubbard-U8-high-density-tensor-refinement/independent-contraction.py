from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import isqrt,ceil
import json,numpy as np
p=Path('qmbl_U8_boundary_gate')
name='tensor_8_54_45_relax_second_all_krylov'
r=json.loads((p/(name+'.json')).read_text())
# Independently define Fock states all A-up, A-down, B-up, B-down
N=12;U=8
@lru_cache(None)
def bits(k):
 return np.array([s for s in range(1<<N) if s.bit_count()==k],dtype=np.int64)
@lru_cache(None)
def states(s):
 a,b=map(bits,s);return (a[:,None] | (b[None,:]<<N)).ravel()
@lru_cache(None)
def lookup(s):return {int(x):i for i,x in enumerate(states(s))}
# exact direct annihilation/creation map using all previous local modes
@lru_cache(None)
def op(s,i,d):
 t=list(s);t[i//N]+=d;t=tuple(t)
 m=states(s);ix=np.flatnonzero(((m>>i)&1)==(d<0))
 sign=np.array([(-1)**(int(x)&((1<<i)-1)).bit_count()for x in m[ix]],np.int8)
 dest=np.array([lookup(t)[int(x)^(1<<i)]for x in m[ix]],np.int64)
 return t,ix,dest,sign
def change(s,x,i,d):
 t,ix,dest,sign=op(s,i,d);out=np.zeros(x.shape[:-1]+(len(states(t)),),np.int64);out[...,dest]=x[...,ix]*sign
 return t,out
edges=[(a,b)for a in range(N)for b in range(a+1,N)if abs(a//4-b//4)+abs(a%4-b%4)==1]
@lru_cache(None)
def H_maps(s):
 m=states(s);out=[]
 for i,j in [(a+sp*N,b+sp*N)for a,b in edges for sp in (0,1)]:
  ix=np.flatnonzero(((m>>i)^(m>>j))&1)
  mid=((1<<j)-1)^((1<<(i+1))-1)
  sig=np.array([-(-1)**(int(z)&mid).bit_count()for z in m[ix]],np.int8)
  dest=np.array([lookup(s)[int(z)^(1<<i)^(1<<j)]for z in m[ix]],np.int64)
  out.append((ix,dest,sig))
 return out
@lru_cache(None)
def D(s):return np.array([(int(x)&(int(x)>>N)&((1<<N)-1)).bit_count()for x in states(s)],np.int64)
def H(s,x):
 assert int(np.abs(x).max())*(2*len(edges)+U*N)<2**63
 out=x*D(s)*U
 for ix,dest,sig in H_maps(s):out[...,dest]+=x[...,ix]*sig
 return out
sa,sb=tuple(r['sa']),tuple(r['sb']);a=np.load(p/'q_8_3_4_5_4.npy',allow_pickle=False).astype(np.int64);b=np.load(p/'q_8_3_4_4_5.npy',allow_pickle=False).astype(np.int64)
assert np.array_equal(a.reshape(len(bits(5)),len(bits(4))).T.ravel(),b)
ops=[(8+j+sp*N,j+sp*N,d)for j in range(4)for sp in (0,1)for d in (-1,1)]
rec={}
def register(path,s,t,a,b):
 assert len(a)==len(states(s)) and len(b)==len(states(t)) and (s[0]+t[0],s[1]+t[1])==(9,9)
 rec[tuple(path)]=(s,t,a,b)
register((),sa,sb,a,b)
# Independently reconstruct factor paths from recorded meanings
for path0 in r['paths'][1:]:
 path=tuple(path0)
 if len(path)==1:
  i,j,d=ops[path[0]];s,x=change(sa,a,i,d);t,y=change(sb,b,j,-d)
 elif len(path)==2:
  s,t,x,y=rec[path[:1]]
  if path[1]==0:x=H(s,x)
  else:assert path[1]==1;y=H(t,y)
 elif path[-1]==2:
  s,t,x,y=rec[path[:1]]
  i,j,d=ops[path[1]];s,x=change(s,x,i,d);t,y=change(t,y,j,-d)
 else:
  assert path[-1]==3
  s,t,x,y=rec[path[:2]]
  if path[1]==0:x=H(s,x);x=np.sign(x)*((np.abs(x)+32)//64)
  else:y=H(t,y);y=np.sign(y)*((np.abs(y)+32)//64)
 register(path,s,t,x,y)
assert len(rec)==209
# Every integer dot exact even with cancellation: full sum abs <= sqrt(sum x² sum y²) <=2^53.
def dot(A,B):
 ma=max(sum(int(i)**2 for i in v)for v in A) if int(np.abs(A).max())**2*A.shape[-1]>=2**63 else int((A*A).sum(axis=-1).max())
 mb=max(sum(int(i)**2 for i in v)for v in B) if int(np.abs(B).max())**2*B.shape[-1]>=2**63 else int((B*B).sum(axis=-1).max())
 lim=isqrt(ma*mb);assert lim<2**63
 if lim<=2**53:
  # independent BLAS sum exact in any grouping
  m=B.astype('float64')@A.astype('float64').T
  assert np.all(m==np.rint(m));return m.astype(np.int64).T.astype(object)
 return (B@A.T).T.astype(object)
def bil(C,D,A,B):
 return sum(int(t)*int(z)for t,z in zip(D.flat,(A@C@B.T).flat))
tab={};norm=energy=dbl=0
for z in r['sectors']:
 s,t=tuple(z['s']),tuple(z['t'])
 A=np.array([rec[tuple(r['paths'][i])][2]for i in z['ia']]);B=np.array([rec[tuple(r['paths'][i])][3]for i in z['ib']])
 for i in z['ia']+z['ib']:assert rec[tuple(r['paths'][i])][:2]==(s,t)
 C=np.array(z['q'],dtype=object);assert C.shape==(len(A),len(B)) and all(type(v)==int for v in C.flat)
 MA=dot(A,A);MB=dot(B,B);HA=dot(A,H(s,A));HB=dot(B,H(t,B))
 assert np.array_equal(HA,HA.T)and np.array_equal(HB,HB.T)
 norm+=bil(C,C,MA,MB);energy+=bil(C,C,HA,MB)+bil(C,C,MA,HB);dbl+=bil(C,C,dot(A,A*D(s)),MB)+bil(C,C,MA,dot(B,B*D(t)))
 tab[s,t]=A,B,C
print('Independent exact onsite/within-region norm',norm,'energy',energy,'doublon',dbl,flush=True)
for (s,t),(A,B,C)in tab.items():
 for i,j,d in ops:
  ss,X=change(s,A,i,d);tt,Y=change(t,B,j,-d)
  if (ss,tt)not in tab:continue
  AA,BB,CC=tab[ss,tt]
  # physical global Fock ordering: B operator picks A parity at instant of action; A-create means B-annihilate first, A-annihilate means B-create second
  sign=-(-1)**(sum(s)-(d<0))
  energy+=sign*bil(C,CC,dot(AA,X),dot(BB,Y))
raw=F(energy,24*norm);old=json.loads((p/(name+'.certified.json')).read_text())
assert norm>0 and str(norm)==old['norm'] and str(energy)==old['num'] and raw==F(old['exact']) and F(dbl,24*norm)==F(old['doublon'])
upper=F(ceil(raw*10**9),10**9);assert upper==F(old['upper'])
print('PASS independent full exact integer state contraction',norm,energy,raw,upper,'doublon',F(dbl,24*norm),flush=True)
