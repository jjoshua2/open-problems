"""Independent tilted26 spectator-gauge local matrix and exact Gram checks."""
import json,sys,itertools
from fractions import Fraction as F
from collections import Counter
from bisect import bisect_left
import numpy as np
from scipy.linalg import cholesky
from math import isqrt
w=json.load(open(sys.argv[1]));q=w['q'];J=F(w['J']);mu=w['mu'];nh=w['nh']
def need(b):
 if not b:raise RuntimeError('exact check failure')
need(isinstance(q,int) and q>0 and isinstance(mu,int) and len(w['cuts'])==10 and all(isinstance(c,int) for c in w['cuts']))
# Alternative two-component quotient key via inverse period matrix numerators modulo determinant.
def key(x,y):return ((5*x+y)%26,(-x+5*y)%26)
rep={key(x,0):(x,0) for x in range(26)}
need(len(rep)==26 and key(5,1)==key(-1,5)==(0,0))
need({key(x,y) for x in range(26) for y in range(26)}==set(rep))
def mappt(x,y):return key(x,y)
def loc(i):return i%3,i//3
edges={tuple(sorted((key(x,y),key(x+dx,y+dy)))) for x,y in rep.values() for dx,dy in [(1,0),(0,1)]}
need(len(edges)==52 and all(sum(p in e for e in edges)==4 for p in rep))
counts=Counter();site=Counter();terms=[]
for kind,edge,sp,c in w['coeff']:
 need(isinstance(c,int) and all(0<=i<9 for i in edge+sp) and len(set(edge+sp))==len(edge+sp))
 if kind=='H':need(not edge and 1<=len(sp)<=4)
 else:
  need(kind in ('K','X') and len(edge)==2 and len(sp)<=2)
  a,b=map(loc,edge);need(abs(a[0]-b[0])+abs(a[1]-b[1])==1)
 terms.append((kind,tuple(edge),sum(1<<i for i in sp),c))
for x,y in reversed(list(rep.values())):
 p=[mappt(x+i%3,y+i//3) for i in range(9)];need(len(set(p))==9);site.update(p)
 for kind,e,s,c in w['coeff']:
  counts[kind,tuple(sorted(p[i] for i in e)),tuple(sorted(p[i] for i in s))]+=c
target={('K',e,()):24*q for e in edges};target.update({('X',e,()):6*J*q for e in edges})
need({k:v for k,v in counts.items() if v}==target and set(site.values())=={9})
print('quotient support census',len(counts),'period-key exact, 52 bonds; 9 sites per translation',flush=True)
# Group spectator weights on each fixed occupancy before applying spin-major CAR.
# Mode indices all up 0..8 then all down 9..17; exact different gauge from interleaved.
def bits(m):return [i for i in range(9) if m>>i&1]
def act(occ,ops):
 x=list(occ);sg=1
 for i,c in ops:
  k=bisect_left(x,i); present=k<len(x) and x[k]==i
  if c==present:return None
  sg*=(-1)**k
  if c:x.insert(k,i)
  else:x.pop(k)
 return tuple(x),sg
def build(h):
 occs=[sum(1<<i for i in o) for o in itertools.combinations(range(9),9-h)]
 E=9-h;nu=(E+1)//2;states=[]
 for o in occs:
  for us in itertools.combinations(bits(o),nu):
   u=sum(1<<i for i in us);dn=o^u
   states.append((tuple(us)+tuple(i+9 for i in bits(dn)),o,u))
 states.sort(reverse=True); ix={s:i for i,(s,o,u) in enumerate(states)}
 EFF={}
 for o in occs:
  holes=511^o;d=-mu*h;op=Counter()
  for kind,e,s,c in terms:
   if s&holes!=s:continue
   if kind=='H':d+=c
   else:op[kind,e]+=c
  EFF[o]=(d,op)
 N=len(states);A=np.zeros((N,N),dtype=np.int64)
 # bound total integer matrix entry to avoid overflow in in-place increments.
 need(4*sum(abs(c) for _,_,_,c in terms)+9*abs(mu)<2**50)
 for j,(s,o,u) in enumerate(states):
  d,op=EFF[o]
  for (kind,(a,b)),c in op.items():
   if not c:continue
   sa='h' if not o>>a&1 else ('u' if u>>a&1 else 'd')
   sb='h' if not o>>b&1 else ('u' if u>>b&1 else 'd')
   if kind=='K':
    if (sa=='h')==(sb=='h'):continue
    dest,src,spin=(a,b,sb) if sa=='h' else (b,a,sa)
    t,sg=act(s,[(src+(9 if spin=='d' else 0),False),(dest+(9 if spin=='d' else 0),True)])
    A[ix[t],j]-=c*sg
   else:
    if sa=='h' or sb=='h' or sa==sb:continue
    d-=2*c
    spin_a=0 if sa=='u' else 9;spin_b=0 if sb=='u' else 9
    t,sg=act(s,[(b+spin_b,False),(b+9-spin_b,True),(a+spin_a,False),(a+9-spin_a,True)])
    A[ix[t],j]+=2*c*sg
  A[j,j]+=d
 need(np.array_equal(A,A.T))
 return A
def psd(A,b):
 n=len(A);M=A.copy();M[np.diag_indices(n)]-=b
 scl=min(5000,isqrt((2**50-1)//max(1,int(np.max(np.abs(M))))))
 need(scl>0 and int(np.max(np.abs(M)))*scl*scl<2**51)
 # Floating Cholesky only an integer proposal. Different shift, basis and scale.
 R=np.rint(cholesky(M.astype(float)-700*np.eye(n),lower=True,check_finite=False)*scl)
 need(np.isfinite(R).all() and float(np.abs(R).max())<2**26)
 I=R.astype(np.int64);need(np.array_equal(I.astype(float),R))
 # Exact row squared norm, bound every dot and partial sum by integer Cauchy.
 mx=int(np.max(np.abs(I)));need(mx*mx*64<2**62)
 norm=np.zeros(n,np.int64)
 for a in range(0,n,64):
  u=I[:,a:a+64];norm+=np.sum(u*u,axis=1,dtype=np.int64);need(np.all(norm>=0) and int(norm.max())<2**53)
 # Accumulate small floating integral dot blocks into int64, check exact roundtrip.
 G=np.zeros((n,n),np.int64)
 for a in range(0,n,64):
  x=R[:,a:a+64];g=x@x.T;U=g.astype(np.int64)
  need(np.array_equal(U.astype(float),g) and int(np.abs(U).max())<2**53)
  G+=U
 need(np.array_equal(G,G.T) and int(np.abs(G).max())<2**53)
 D=M*scl*scl-G
 need(np.array_equal(D,D.T) and int(np.abs(D).max())*n<2**62)
 margin=int(np.min(2*np.diag(D)-np.abs(D).sum(axis=1,dtype=np.int64)));need(margin>0)
 return margin
m=[]
for h in range(10):
 A=build(h);z=psd(A,w['cuts'][h]);m.append(z);print('h',h,'dim',len(A),'cut',w['cuts'][h],'strict DD margin',z,flush=True)
e=F(min(w['cuts']),24*q)+F(9*mu*nh,24*q*26)
print('PASS',json.dumps(dict(J=str(J),nh=nh,site=str(e),margin=min(m))),flush=True)
