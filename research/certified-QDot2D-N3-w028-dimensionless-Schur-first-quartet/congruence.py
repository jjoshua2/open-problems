"""Compare immutable author Cartesian and peer circular proof through exact basis congruence."""
from fractions import Fraction as F
from collections import Counter,defaultdict
from pathlib import Path
import json,hashlib
S=10**50;Z=(0,0)
A=Path('../qdot_N3_w0444445_mean_square_author_prelock'); P=Path('../qdot_N3_w0444445_mean_square_peer_fresh')
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def ldj(p):return json.loads(p.read_text())
def cvmat(m):return [[F(x) for x in row] for row in m]
def ov(x,y):return max(x[0],y[0])<=min(x[1],y[1])
def add(x,y):return x[0]+y[0],x[1]+y[1]
def scale(x,c):return min(c*x[0],c*x[1]),max(c*x[0],c*x[1])
def neg(x):return -x[1],-x[0]
def sub(x,y):return add(x,neg(y))
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def sc50(x,c):return floor(min(c*x[0],c*x[1])),ceil(max(c*x[0],c*x[1]))
def mul(x,y):
 z=[a*b for a in x for b in y];return min(z)//S,-(-max(z)//S)
def div(x,y):
 assert y[0]>0
 return min(a*S//b for a in x for b in y),max(-(-a*S//b) for a in x for b in y)
def sq(x):
 lo=min(a*a for a in x) if x[0]*x[1]>0 else 0;hi=max(a*a for a in x)
 return lo//S,-(-hi//S)
def ld(A):
 n=len(A);L=[[Z]*n for _ in A];p=[]
 for i in range(n):
  d=tuple(A[i][i])
  for k in range(i):d=sub(d,mul(sq(L[i][k]),p[k]))
  assert d[0]>0;p.append(d)
  for j in range(i+1,n):
   z=tuple(A[j][i])
   for k in range(i):z=sub(z,mul(mul(L[j][k],L[i][k]),p[k]))
   L[j][i]=div(z,d)
 return p
def trans(M,T):
 n=len(T)
 return multiply([list(t) for t in zip(*T)],multiply(M,T))
def congr(M,T):
 n=len(T);out=[]
 for i in range(n):
  row=[]
  for j in range(n):
   v=(F(0),F(0))
   for k in range(n):
    if not T[k][i]:continue
    for l in range(n):
     c=T[k][i]*T[l][j]
     if c:v=add(v,scale(M[k][l],c))
   row.append(v)
  out.append(row)
 return out
def ovmat(X,Y):
 return all(ov(X[i][j],Y[i][j]) for i in range(len(X)) for j in range(len(X)))
def multiply(X,Y):
 return [[sum(X[i][k]*Y[k][j] for k in range(len(Y))) for j in range(len(Y[0]))] for i in range(len(X))]
def invert(M):
 n=len(M);R=[row[:]+[F(i==j) for j in range(n)] for i,row in enumerate(M)]
 for k in range(n):
  j=next(i for i in range(k,n) if R[i][k]);R[k],R[j]=R[j],R[k]
  d=R[k][k];R[k]=[x/d for x in R[k]]
  for j in range(n):
   if j!=k and R[j][k]:
    d=R[j][k];R[j]=[a-d*b for a,b in zip(R[j],R[k])]
 return [r[n:] for r in R]
def transformation(P,A):
 # Solve every literal author polynomial simultaneously in independent peer span.
 keys=sorted(set().union(*(x.keys() for x in P+A)));n=len(P)
 R=[[p.get(k,F(0)) for p in P]+[a.get(k,F(0)) for a in A] for k in keys]
 for c in range(n):
  j=next(i for i in range(c,len(R)) if R[i][c]);R[c],R[j]=R[j],R[c]
  d=R[c][c];R[c]=[x/d for x in R[c]]
  for i in range(len(R)):
   if i!=c and R[i][c]:
    d=R[i][c];R[i]=[x-d*y for x,y in zip(R[i],R[c])]
 assert all(not any(row) for row in R[n:])
 T=[row[n:] for row in R[:n]]
 Ti=invert(T);Id=[[F(i==j) for j in range(n)] for i in range(n)]
 assert multiply(T,Ti)==Id and multiply(Ti,T)==Id
 for j in range(n):
  for k in keys:assert sum(T[i][j]*P[i].get(k,F(0)) for i in range(n))==A[j].get(k,F(0))
 return T,Ti
def product_poly(p,q):
 out=defaultdict(F)
 for a,v in p.items():
  for b,w in q.items():
   z=tuple(x+y for x,y in zip(a,b))
   assert (z[0]+z[1])%2==0
   if (z[0]+z[2])%2 or (z[1]+z[3])%2:continue
   out[z]+=v*w
 return {k:v for k,v in out.items() if v}
def h0(N,shell,omega):
 assert all(N[i][j]==0 for i in range(len(N)) for j in range(len(N)) if shell[i]!=shell[j])
 return [[omega*(shell[i]+3)*N[i][j] for j in range(len(N))] for i in range(len(N))]
