#!/usr/bin/env python3
"""Literal finite Fock selective particle-hole and SU(2) sign controls.
4-site bipartite open square diagnostic; same CAR algebra applies actual even P.
"""
import numpy as np
from scipy.sparse import csr_matrix,eye
from itertools import product
N=4;D=1<<(2*N);I=eye(D,dtype=np.int64,format='csr')
def annih(i):
 a=[];b=[];v=[]
 for s in range(D):
  if s>>i&1:
   a.append(s^(1<<i));b.append(s);v.append((-1)**((s&((1<<i)-1)).bit_count()))
 return csr_matrix((v,(a,b)),shape=(D,D),dtype=np.int64)
def eq(a,b):
 c=(a-b).tocsr();c.eliminate_zeros();assert c.nnz==0
def comm(a,b):return a@b-b@a
C=[annih(i)for i in range(2*N)]
for i,j in product(range(2*N),repeat=2):
 eq(C[i]@C[j].T+C[j].T@C[i],I if i==j else 0*I)
 eq(C[i]@C[j]+C[j]@C[i],0*I)
E=[(0,1),(0,2),(1,3),(2,3)]
eta=[1,-1,-1,1]
def build(c,U):
 n=[x.T@x for x in c]
 H=sum((-c[i+s*N].T@c[j+s*N]-c[j+s*N].T@c[i+s*N]for i,j in E for s in(0,1)),0*I)
 H+=U*sum((n[i]@n[i+N]for i in range(N)),0*I)
 return H,n
for u in [4,8]:
 H,n=build(C,-u);R,_=build(C,u)
 A=sum(n[:N],0*I);B=sum(n[N:],0*I)
 cup=[eta[i]*C[i].T for i in range(N)]+C[N:]
 cdn=C[:N]+[eta[i]*C[i+N].T for i in range(N)]
 cboth=[eta[i%N]*C[i].T for i in range(2*N)]
 eq(build(cup,-u)[0],R-u*B)
 eq(build(cdn,-u)[0],R-u*A)
 eq(build(cboth,u)[0],R+u*(N*I-A-B))
 P=sum((C[i].T@C[i+N]for i in range(N)),0*I)
 Z=A-B
 eq(comm(H,P),0*I);eq(comm(H,P.T),0*I);eq(comm(H,Z),0*I)
 eq(comm(Z,P),2*P);eq(comm(P,P.T),Z)
 print('literal full Fock CAR/Uspin/PH control PASS',u)
