import numpy as np
from itertools import product
from exact_transfer import F,dense,charge_sparse
rng=np.random.default_rng(330)
def full(A):
 v=[]
 for p in product(range(A[0].shape[1]),repeat=len(A)):
  t=np.array([[1]],dtype=object)
  for k,i in enumerate(p):t=t@A[k][:,i,:]
  v.append(int(t[0,0]))
 return np.array(v,dtype=object)
def kron(ops):
 a=np.array([[1]],dtype=object)
 for O in ops:a=np.kron(a,O)
 return a
# generate arbitrary charge-respecting tensors; both real nonorthogonal and arbitrary MPO
physical=[-1,0,0,1];N=3
qa=[[0],[-1,0,0,1],[-1,0,1],[0]]
qb=[[0],[-1,0,1,1],[-1,0,0,1],[0]]
def tensors(q):
 out=[]
 for k in range(N):
  shape=(len(q[k]),len(physical),len(q[k+1]))
  A=rng.integers(-3,4,size=shape).astype(object)
  mask=np.array(q[k])[:,None,None]+np.array(physical)[None,:,None]==np.array(q[k+1])[None,None,:]
  A[~mask]=0;out.append(A)
 return out
G=np.array([[2,0,0,0],[0,3,1,0],[0,1,4,0],[0,0,0,5]],dtype=object)
for case in range(12):
 A=tensors(qa);B=tensors(qb)
 if case%3==1:B=A;qb0=qa
 elif case%3==2:
  # exact physical inversion (swap ±1, identity zero); virtual charges negate.
  B=[T[:,[3,1,2,0],:] for T in A];qb0=[[-q for q in x]for x in qa]
 else:qb0=qb
 va=full(A);vb=full(B)
 O=[rng.integers(-2,3,size=(4,4)).astype(object)for _ in range(4)]
 # MPO: O0⊗G⊗O1 + G⊗O2⊗O3 (arbitrary non-charge conserving operators allowed)
 mp=[(1,2,[(0,0,F(O[0])),(0,1,F(G))]),(2,2,[(0,0,F(G)),(1,1,F(O[2]))]),(2,1,[(0,0,F(O[1])),(1,0,F(O[3]))])]
 actual=(int(va@kron([G]*N)@vb),int(va@(kron([O[0],G,O[1]])+kron([G,O[2],O[3]]))@vb))
 assert dense(A,B,qa,qb0,physical,mp,F(G))==actual==charge_sparse(A,B,qa,qb0,physical,mp,F(G))
 print('exact dense/charge/brute case',case,actual)
print('PASS: arbitrary integer nonorthogonal metric/MPO, 12 cases including charge inversion')
# Degenerate one-site endpoints, zero MPO channels and exact cancellation.
A=[np.array([[[0],[2],[3],[0]]],dtype=object)];q=[[0],[0]]
zero=np.zeros((4,4),dtype=object);mp=[(1,1,[(0,0,F(zero)),(0,0,F(G)),(0,0,F(-G))])]
assert dense(A,A,q,q,physical,mp,F(G))==charge_sparse(A,A,q,q,physical,mp,F(G))==(60,0)
print('PASS: one-site exact cancellation and zero operator')
