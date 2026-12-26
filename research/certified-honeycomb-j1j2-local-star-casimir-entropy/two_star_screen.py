import numpy as np
from itertools import combinations
N=6
# center vertices 0,1, with neighbors 1,2,3 and 0,4,5.
def pair(i,j):
 a=np.zeros((1<<N,1<<N))
 for s in range(1<<N):
  same=((s>>i)^(s>>j))&1==0
  a[s,s]=.25 if same else -.25
  if not same:a[s^((1<<i)|(1<<j)),s]=.5
 return a
stars=[[0,1,2,3],[1,0,4,5]]
def mk(g):
 H=np.zeros((64,64));P=np.zeros_like(H);Q=np.zeros_like(H);C=np.zeros_like(H)
 for a,*b in stars:
  n=sum(pair(a,i)for i in b);d=sum(pair(i,j)for i,j in combinations(b,2))
  total=3*np.eye(64)+2*(n+d)
  p=(total-2*np.eye(64))@(total-6*np.eye(64))/12
  q=(d+.75*np.eye(64))/1.5 # j=3/2
  C+=total@(total-2*np.eye(64))/24
  H+=.5*n+g*d;P+=p;Q+=q
 return H,P,Q,C
for g,U in [(0.25,-.426719952),(.3,-.417390351)]:
 H,P,Q,C=mk(g)
 for name,A in [('star singlet',P),('neighbor low spin',2*np.eye(64)-Q),('star quintet',C)]:
  res=[]
  for a in np.geomspace(.001,8,250):
   s=1 if name!='star quintet' else -1
   L=np.linalg.eigvalsh(H+s*a*A)[0]/2
   res.append(((L-U)/a,a,L))
  print(g,name,max(res))
