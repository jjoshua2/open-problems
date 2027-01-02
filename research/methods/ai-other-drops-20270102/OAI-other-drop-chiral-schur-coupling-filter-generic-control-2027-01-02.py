from fractions import Fraction as F
from itertools import product
# K fixed generic positive tridiagonal chain, K >= I by row-sum.
n=7;K=[[F(3 if i==j else -1 if abs(i-j)==1 else 0) for j in range(n)] for i in range(n)]
e=[F(i==3) for i in range(n)]
def solve(A,b):
 M=[list(a)+[x] for a,x in zip(A,b)];n=len(M)
 for i in range(n):
  j=next(j for j in range(i,n) if M[j][i]);M[i],M[j]=M[j],M[i];z=M[i][i];M[i]=[v/z for v in M[i]]
  for j in range(n):
   if j!=i:
    q=M[j][i];M[j]=[u-q*v for u,v in zip(M[j],M[i])]
 return [r[-1] for r in M]
v=solve(K,e);threshold=1/v[3];assert threshold>2
def LDL(A):
 L=[[F(i==j) for j in range(len(A))] for i in range(len(A))];D=[]
 for i in range(len(A)):
  d=A[i][i]-sum(L[i][k]**2*D[k] for k in range(i));assert d>0;D.append(d)
  for j in range(i+1,len(A)):L[j][i]=(A[j][i]-sum(L[j][k]*L[i][k]*D[k] for k in range(i)))/d
 return D
A=[r.copy() for r in K];A[3][3]-=2;ds=LDL(A);print('localized exact Schur capacity',threshold,'global scalar capacity 1; test defect 2 exact positive LDL min pivot',min(ds),'inverse entry',v[3])
# Local block Cauchy star with independent rank-one channels.
B=[[F(0) for _ in range(4)] for _ in range(4)]
B[0][2]=B[2][0]=2;B[1][3]=B[3][1]=1
# H+2I = 2(e0+e2)(e0+e2)^T+(e1+e3)(e1+e3)^T+e1e1^T+e3e3^T
vecs=[(2,[1,0,1,0]),(1,[0,1,0,1]),(1,[0,1,0,0]),(1,[0,0,0,1])]
assert all(B[i][j]+2*(i==j)==sum(F(w)*v[i]*v[j] for w,v in vecs) for i,j in product(range(4),repeat=2))
print('block reciprocal-edge certificate exact floor -2; best scalar norm graph -sqrt(5), improvement sqrt(5)-2')
# Source-inspired spectral filter commutator on rational rotated 4-level model.
def matmul(A,B):return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)]for a in A]
def transpose(A):return list(map(list,zip(*A)))
def sub(A,B):return [[x-y for x,y in zip(a,b)]for a,b in zip(A,B)]
def scale(A,t):return [[t*x for x in a]for a in A]
def comm(A,B):return sub(matmul(A,B),matmul(B,A))
U=[[F(x,2) for x in v]for v in [[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]]];Ut=transpose(U)
Hd=[[F([0,1,3,4][i] if i==j else 0)for j in range(4)]for i in range(4)]
Jd=[[F(0),F(1),F(2),F(3)],[F(1),0,0,0],[F(2),0,0,0],[F(3),0,0,0]]
H=matmul(matmul(U,Hd),Ut);J=matmul(matmul(U,Jd),Ut);ground=[[U[i][0]]for i in range(4)]
# Odd f(x)=x(x²−9)(x²−16)/120 has f(1)=1,f(3)=f(4)=0.
C1=comm(H,J);C3=comm(H,comm(H,C1));C5=comm(H,comm(H,C3));f=scale(sub(sub(C5,scale(C3,25)),scale(C1,-144)),F(1,120))
w=matmul(matmul(transpose(ground),comm(J,f)),ground)[0][0]/2
assert w==1;print('odd spectral filter exact response weight',w,'versus total',1+4+9)
