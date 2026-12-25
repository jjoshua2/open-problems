from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
from math import lcm
import json,numpy as np
from flint import fmpz_mat
# Independent P0 singlet projector via exact nullspace of raising matrix from
# Mz=0 to Mz=1, embedded in full 64-state Hilbert.
N=6;B=[m for m in range(64)if m.bit_count()==3];C=[m for m in range(64)if m.bit_count()==4];ix={m:i for i,m in enumerate(C)}
Q=[[F(0)for _ in B]for _ in C]
for j,m in enumerate(B):
 for i in range(6):
  if not(m>>i&1):Q[ix[m|1<<i]][j]=F(1)
def kernel(A):
 A=[r[:]for r in A];piv=[];i=0
 for j in range(len(A[0])):
  z=next((k for k in range(i,len(A))if A[k][j]),None)
  if z is None:continue
  A[i],A[z]=A[z],A[i];d=A[i][j];A[i]=[v/d for v in A[i]]
  for k in range(len(A)):
   if k!=i:
    d=A[k][j]
    if d:A[k]=[x-d*y for x,y in zip(A[k],A[i])]
  piv.append(j);i+=1
  if i==len(A):break
 free=[j for j in range(len(A[0]))if j not in piv];V=[]
 for j in free:
  w=[F(0)]*len(A[0]);w[j]=F(1)
  for k,g in enumerate(piv):w[g]=-A[k][j]
  D=lcm(*[z.denominator for z in w]);V.append([int(z*D)for z in w])
 return np.array(V,dtype=np.int64).T
K=kernel(Q);assert K.shape==(20,5);assert np.all(np.array(Q,dtype=object)@K==0)
def inverse(A):
 n=len(A);M=[[F(int(A[i,j]))for j in range(n)]+[F(i==j)for j in range(n)]for i in range(n)]
 for j in range(n):
  k=next(k for k in range(j,n)if M[k][j]);M[k],M[j]=M[j],M[k];x=M[j][j];M[j]=[v/x for v in M[j]]
  for k in range(n):
   if k!=j:
    x=M[k][j];M[k]=[a-x*b for a,b in zip(M[k],M[j])]
 return np.array([r[n:]for r in M],dtype=object)
def proj(V):
 G=V.T@V;A=V@inverse(G)@V.T
 d=lcm(*[z.denominator for z in A.flat]);return np.array(A*d,dtype=np.int64),d
p0,d0=proj(K)
S=np.zeros((64,64),dtype=np.int64);S[np.ix_(B,B)]=p0;p0=S
def valence(offset):
 v=np.zeros(64,dtype=np.int64);pairs=[((offset+i)%6,(offset+i+1)%6)for i in(0,2,4)]
 for bits in product((0,1),repeat=3):
  m=sum(1<<(a if b else c)for (a,c),b in zip(pairs,bits));v[m]=(-1)**sum(bits)
 return v
V=np.column_stack([valence(0),valence(1)]);G=V.T@V;assert abs(G[0,1])==2
pr,dr=proj(V);assert np.array_equal(p0@pr,d0*pr)
for A,d,r in [(p0,d0,5),(pr,dr,2)]:assert np.array_equal(A@A,d*A)and np.trace(A)==d*r
# Independent geometry direct dual triangles to make NN and NNN.
R=[(0,0,0),(0,0,1),(1,0,0),(1,-1,1),(1,-1,0),(0,-1,1)];R2=[(x+1,y,s)for x,y,s in R];S=sorted(set(R)|set(R2));inds=[[S.index(x)for x in Q]for Q in(R,R2)]
orb=[[(0,1,1),(8,9,1)],[(0,2,2),(1,3,2),(6,8,2),(7,9,2)],[(0,3,1),(1,2,1),(6,9,1),(7,8,1)],[(0,4,2),(1,5,2),(4,8,2),(5,9,2)],[(2,4,2),(3,5,2),(4,6,2),(5,7,2)],[(2,5,1),(3,4,1),(4,7,1),(5,6,1)],[(2,6,2),(3,7,2)],[(4,5,1)]]
L=7;VV=list(product(range(L),range(L),range(2)))
def wrap(q):return(q[0]%L,q[1]%L,q[2])
def corners(q):
 x,y,s=q
 if s==0:return frozenset(((x,y),((x+1)%L,y),(x,(y+1)%L)))
 return frozenset((((x+1)%L,(y+1)%L),((x+1)%L,y),(x,(y+1)%L)))
D={};adj={v:set()for v in VV}
for v in VV:
 for e in combinations(corners(v),2):D.setdefault(frozenset(e),[]).append(v)
for a,b in D.values():adj[a].add(b);adj[b].add(a)
NN={frozenset((a,b))for a in VV for b in adj[a]};NNN={frozenset((a,b))for a in VV for x in adj[a]for b in adj[x]if a!=b}
assert sorted(e for o in orb for e in o)==sorted((i,j,t)for i,j in combinations(range(10),2)for t,E in [(1,NN),(2,NNN)]if frozenset((wrap(S[i]),wrap(S[j])))in E)
# independent explicit rotation of dual-cell labels: s=0 triangle rotates x,y->-x-y-? from physical
# derive from source coordinates transform (verified against direct NN/NNN).
def rotate(p):x,y,s=p;return(-x-y-s,x,s)
def invert(p):x,y,s=p;return(-x,-y,1-s)
def transform(p,k,inv):
 for _ in range(k):p=rotate(p)
 return invert(p)if inv else p
for k,inv in product(range(3),range(2)):
 T={v:wrap(transform(v,k,inv))for v in VV};assert len(set(T.values()))==len(VV)
 for E in(NN,NNN):assert {frozenset(T[a]for a in e)for e in E}==E
# local projected matrices, independent bit swap without explicit Pauli op.
words=[m for m in range(1024)if m.bit_count()==5];ix={m:i for i,m in enumerate(words)};n=len(words)
def bond(i,j):
 A=-np.eye(n,dtype=np.int64)
 for k,w in enumerate(words):
  z=w^(((1<<i)|(1<<j))if (w>>i^w>>j)&1 else 0)
  A[ix[z],k]+=2
 return A
def lift(A,I):
 out=np.zeros((n,n),dtype=np.int64)
 for k,w in enumerate(words):
  a=sum(((w>>i)&1)<<j for j,i in enumerate(I));other=w&~sum(1<<i for i in I)
  for b in np.nonzero(A[:,a])[0]:
   v=other|sum(((int(b)>>j)&1)<<i for j,i in enumerate(I));out[ix[v],k]=A[b,a]
 return out
P={'singlet':(sum(lift(p0,I)for I in inds),d0),'resonance':(sum(lift(pr,I)for I in inds),dr)}
M=[sum(bond(i,j)for i,j,t in o)for o in orb]
def FM(A):return fmpz_mat(A.shape[0],A.shape[1],[int(x)for x in A.flat])
rows=json.load(open('rows.json'))
for r in rows:
 J=F(r['J']);lam=F(r['lam']);c=F(r['c']);w=list(map(F,r['weights']))
 counts=Counter();hc=Counter()
 for k,inv in product(range(3),range(2)):
  T=[transform(p,k,inv)for p in S]
  for dx,dy in product(range(L),repeat=2):
   Q=[wrap((x+dx,y+dy,s))for x,y,s in T]
   for I in inds:hc[frozenset(Q[i]for i in I)]+=1
   for W,o in zip(w,orb):
    for i,j,t in o:counts[frozenset((Q[i],Q[j]))]+=W/len(o)
 assert set(counts)==NN|NNN and all(counts[e]==12*(F(1)if e in NN else J)for e in counts)
 assert len(hc)==L*L and set(hc.values())=={12}
 A,pd=P[r['name']];W=[a/(4*len(o))for a,o in zip(w,orb)];lp=lam/pd;den=lcm(*[v.denominator for v in W+[lp,c]])
 H=sum(int(a*den)*m.astype(object)for a,m in zip(W,M))+int(lp*den)*A.astype(object)-int(c*den)*np.eye(n,dtype=object);assert np.array_equal(H,H.T)
 # independently generate different dyadic witness and verify exact integer Gram.
 scale=1<<29;V=np.rint(np.linalg.cholesky(H.astype(float)/den-4e-5*np.eye(n))*scale).astype(np.int64)
 D=FM(H)*scale**2-den*(FM(V)*FM(V).transpose());assert D==D.transpose()
 margin=min(int(D[i,i])-sum(abs(int(D[i,j]))for j in range(n)if i!=j)for i in range(n));assert margin>0
 assert (c-4*F(r['old_upper']))/(2*lam)==F(r['old_bound'])>0 and (c-4*F(r['upper']))/(2*lam)==F(r['bound'])>0
 print('alternate exact',J,r['name'],'margin',margin,'old',r['old_bound'],'new',r['bound'],flush=True)
print('PASS independent nullspace projectors, dual geometry, exact Gram and local bounds')
