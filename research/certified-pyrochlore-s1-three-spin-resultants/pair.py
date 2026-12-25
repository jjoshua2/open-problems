from itertools import product,combinations
from math import comb,prod,lcm
from fractions import Fraction as F
import numpy as np
import sympy as sp
from scipy.sparse import coo_matrix,csr_matrix,eye
from scipy.linalg import eigvalsh,eigh,qr
from flint import fmpz_mat
from time import monotonic
import json
# Full 7 physical spin1 in global Mz0, every SU2 scalar total-spin multiplet represented.
B=[k for k in product(range(3),repeat=7)if sum(k)==7];n=len(B);idx={k:i for i,k in enumerate(B)}
assert n==sum(1 for t in product((-1,0,1),repeat=7)if sum(t)==0)==393
G=np.array([prod(comb(2,k)for k in ks)for ks in B],dtype=np.int64)
I=eye(n,dtype=np.int64,format='csr')
def maxrows(A):return max(map(int,np.asarray(abs(A).sum(axis=1)).ravel()))
def mul(A,B):
 assert maxrows(A)*maxrows(B)<2**62
 return A@B
def cas(inds):
 rows=[];cols=[];v=[]
 for i,ks in enumerate(B):
  diag=2*len(inds)
  for p,q in combinations(inds,2):
   diag+=2*(ks[p]-1)*(ks[q]-1)
   for r,s in ((p,q),(q,p)):
    if ks[r]<2 and ks[s]>0:
     k=list(ks);k[r]+=1;k[s]-=1
     rows.append(idx[tuple(k)]);cols.append(i);v.append((ks[r]+1)*(3-ks[s]))
  rows.append(i);cols.append(i);v.append(diag)
 C=coo_matrix((np.array(v,dtype=np.int64),(rows,cols)),shape=(n,n)).tocsr()
 A=G[:,None]*C.toarray();assert np.array_equal(A,A.T)
 return C
C=cas((0,1,2,3))+cas((0,4,5,6))
def proj(T,s,last):
 N=I.copy();d=1
 for k in range(last+1):
  if k!=s:N=mul(N,T-k*(k+1)*I);d*=s*(s+1)-k*(k+1)
 assert (mul(N,N)-d*N).nnz==0 and (mul(T,N)-s*(s+1)*N).nnz==0
 A=G[:,None]*N.toarray();assert np.array_equal(A,A.T)
 return N,d
# P_s(total triple) scaled exact spectral projectors; individual denominator may negative.
Qs=[csr_matrix((n,n),dtype=np.int64)for _ in range(4)];den=[0]*4
for tetra in [(0,1,2,3),(0,4,5,6)]:
 for tri in combinations(tetra,3):
  T=cas(tri);projs=[]
  for s in range(4):
   N,d=proj(T,s,3);projs.append((N,d));Qs[s]+=N;den[s]=4*d
  D=lcm(*(abs(d)for _,d in projs))
  assert (sum((N*(D//d)for N,d in projs),csr_matrix((n,n),dtype=np.int64))-D*I).nnz==0
  assert (sum((s*(s+1)*N*(D//d)for s,(N,d)in enumerate(projs)),csr_matrix((n,n),dtype=np.int64))-D*T).nnz==0
print('exact triple projectors and full 7-spin sector assembled',n,den,flush=True)
GI=np.diag(G);CG=G[:,None]*C.toarray();QG=[G[:,None]*q.toarray() for q in Qs]
def exact_mat(x):return fmpz_mat(x.shape[0],x.shape[1],[int(z)for z in x.flat])
def certify(A,name):
 assert np.array_equal(A,A.T)
 Amax=max(abs(int(z))for z in A.flat)
 # A is arbitrary-scale integer, entries checked representable; numeric factor only proposal.
 assert Amax<2**53
 Af=np.asarray(A,dtype=float)
 mine=float(eigvalsh(Af,subset_by_index=[0,0])[0]);assert mine>0,(name,mine)
 shift=mine/4
 # choose dyadic factor scale and exact FLINT Gram; no int64/float product used as evidence.
 D=2**35
 L=np.rint(np.linalg.cholesky(Af-shift*np.eye(n))*D)
 assert np.all(np.isfinite(L)) and np.max(abs(L))<2**62
 X=exact_mat(L.astype(np.int64));M=exact_mat(A)*D**2-X*X.transpose()
 margin=min(int(M[i,i])-sum(abs(int(M[i,j]))for j in range(n)if j!=i)for i in range(n))
 assert margin>0,(name,mine,margin)
 print(name,'Amax',Amax,'min approx',mine,'strict margin',margin,flush=True)
 return dict(name=name,D=str(D),margin=str(margin),Amax=Amax)
def lin(name,s,sg,lam,c):
 # local form: sg*Q_s <= c I + lam*Csum (Q_s includes averaged per tetra).
 d=den[s];D=lcm(abs(d),lam.denominator,c.denominator)
 coeff=[int(c*D),int(lam*D),-sg*(D//d)]
 # exact int64 assembly guard
 assert sum(abs(k)*max(abs(int(z))for z in A.flat)for k,A in zip(coeff,[GI,CG,QG[s]]))<2**62
 A=coeff[0]*GI+coeff[1]*CG+coeff[2]*QG[s]
 r=certify(A,name);r.update(s=s,sg=sg,lam=str(lam),c=str(c),qscale=D)
 return r
# rational support selections, negative c corresponds to lower bound q_s.
tests=[
 ('ground q2 lower',2,-1,F(1,40),-F(5,36)),
 ('q1 universal upper',1,1,F(0),F('1.807')),
 ('q3 refined upper',3,1,F(3,50),-F(1,18)),
]
TTEST=[('.05','.431','.018406','.109873'),('.1','.393','.014312','.090090'),('.15','.358','.010921','.072421'),('.2','.326','.008199','.057174'),('.25','.296','.006079','.044443'),('.3','.27','.004456','.034024'),('.35','.245','.003211','.025501'),('.4','.222','.00224','.018434'),('.45','.202','.001465','.012451'),('.5','.183','.00083','.007265'),('.55','.165','.000298','.002680')]
for t,b,l,m in TTEST:tests.append(('q2 at T'+t,2,-1,F(l),-F(m)))
results=[lin(*t)for t in tests]
# Complete kernel q2: use exact positive integer matrix G*(nonnegative Pnum), no denominator needed.
A=QG[2]*(1 if den[2]>0 else -1);assert np.array_equal(A,A.T)
# Frozen exact integer nullspace proposals from independent numeric chart; validity below exact.
piv=[196,45,267,82]
Q=np.array([[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,1,0,0],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,1,0,0],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,1,0,0],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,1,0,0],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,1,0,0],[0,1,0,0],[0,1,0,0],[1,0,0,0],[0,1,0,0],[0,1,0,0],[0,1,0,0],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,1,0,0],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,1,0,0],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,1,0,0],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,1,0,0],[0,0,0,1],[0,1,0,0],[0,1,0,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0],[0,0,1,0]],dtype=np.int64)
assert Q.shape==(n,4)
assert all(sum(int(A[i,k])*int(Q[k,j])for k in range(n))==0 for i in range(n) for j in range(4))
assert np.array_equal(Q[piv,:],np.diag(np.diag(Q[piv,:]))) and all(Q[piv[j],j]!=0 for j in range(4))
# Rank correction exact bounded integer; q vectors independently certified in kernel.
assert max(abs(int(z))for z in Q.flat)**2*4*720+max(abs(int(z))for z in A.flat)<2**62
Aaug=A+720*(Q@Q.T)
r=certify(Aaug,'no-q2 kernel rank correction')
# Exact kernel compression Csum >=64/7; Gram metric in scaled basis.
QQ=sp.Matrix(Q.tolist());MM=QQ.T*(sp.Matrix(CG.tolist())-sp.Rational(64,7)*sp.Matrix(GI.tolist()))*QQ
assert MM==MM.T
pivots=[]
for i in range(4):
 d=MM[i,i];assert d>=0
 pivots.append(str(d))
 if d==0:assert all(MM[i,j]==0 for j in range(i+1,4));continue
 for j in range(i+1,4):
  for k in range(j,4):MM[j,k]-=MM[i,j]*MM[i,k]/d;MM[k,j]=MM[j,k]
print('KERNEL COMPLETE and Csum >=64/7',pivots,flush=True)
print('RESULT',json.dumps(dict(results=results,kernel=dict(pivot_rows=piv,Q=Q.tolist(),certificate=r,compressed_pivots=pivots)),separators=(',',':')))
