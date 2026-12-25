# Independent Clifford reordering and spin-spectrum calibration for honeycomb Majorana parity.
from itertools import product
from math import prod
import numpy as np
from fractions import Fraction as F
from scipy.linalg import eigvalsh
def perm_sign(p):
 return (-1)**sum(p[i]>p[j]for i in range(len(p))for j in range(i+1,len(p)))
def make(nx,ny):
 cells=list(product(range(nx),range(ny)));m=len(cells);idx={x:i for i,x in enumerate(cells)}
 E=[]
 for x,y in cells:
  a=idx[x,y]
  for z,b in enumerate((idx[(x+1)%nx,y],idx[x,(y+1)%ny],idx[x,y])):
   E.append((a,m+b,z))
 assert len(set((v,c)for a,b,c in E for v in (a,b)))==6*m
 # product D in site ordering b^x b^y b^z c. Target product gauge pair b's and matter A_i,B_i pairs, all factors i.
 # phase i^{(#bonds + #matterpairs)}=i^{4m}=1.
 order=[4*a+z for a,b,z in E for a in (a,b)]+[4*x+3 for a in range(m)for x in (a,m+a)]
 assert sorted(order)==list(range(8*m))
 sign=perm_sign(order)
 return m,E,sign
def gauge_classes(m,E):
 # independent DSU spanning-tree representative, tree edges +1.
 p=list(range(2*m))
 def find(x):
  while p[x]!=x:x=p[x]
  return x
 chords=[]
 for i,(a,b,z)in enumerate(E):
  A,B=find(a),find(b)
  if A!=B:p[A]=B
  else:chords.append(i)
 assert len(chords)==m+1
 for bits in range(1<<len(chords)):
  u=[1]*len(E)
  for j,k in enumerate(chords):u[k]=(-1)**((bits>>j)&1)
  yield u
def spin_spectrum(m,E,Jsign=1):
 # exact Pauli Hamiltonian matrix integer real; Y/Y flip sign from i factors.
 N=1<<(2*m);H=np.zeros((N,N))
 for x in range(N):
  for a,b,z in E:
   f=(x>>a)&1;g=(x>>b)&1
   if z==2:H[x,x]+=Jsign*(1-2*f)*(1-2*g)
   else:
    q=x^(1<<a)^(1<<b)
    H[q,x]+=Jsign*(1 if z==0 else -(1-2*f)*(1-2*g))
 assert np.array_equal(H,H.T)
 return eigvalsh(H)
def maj_spectrum(m,E,sign,Jsign=1):
 out=[]
 for u in gauge_classes(m,E):
  K=np.zeros((m,m))
  for a,b,z in E:K[a,b-m]=u[E.index((a,b,z))]
  # Hamilton H=-i J u c_A c_B. Orthogonal SVD gives sign det(U)det(V).
  A,s,V=np.linalg.svd(K)
  orient=round(np.linalg.det(A)*np.linalg.det(V))
  assert orient in (-1,1)
  # D_all = sign * product(u) * P_c; P_c=detA detV P_new. P_new=prod(2n-1).
  p=sign*prod(u)*orient
  for bits in range(1<<m):
   y=[1 if bits>>j&1 else -1 for j in range(m)]
   if prod(y)==p:out.append(-Jsign*sum(v*w for v,w in zip(s,y)))
 return np.sort(out)
for nx,ny in ((2,2),):
 m,E,sign=make(nx,ny);assert m==4
 for j in (1,-1):
  a=spin_spectrum(m,E,j);b=maj_spectrum(m,E,sign,j)
  assert len(a)==len(b)==1<<(2*m)
  assert max(abs(a-b))<1e-10
  print('full spin spectrum calibration',nx,ny,'global clifford sign',sign,'Jsign',j,'ground',a[0],'max error',max(abs(a-b)))
