from fractions import Fraction as F
from itertools import combinations,product
from math import comb,prod
import sympy as sp,json
B=[k for k in product(range(3),repeat=4)if sum(k)==4];n=len(B);idx={k:i for i,k in enumerate(B)};assert n==19
G=sp.diag(*(prod(comb(2,j)for j in k)for k in B));I=sp.eye(n)
def C(inds):
 A=sp.zeros(n)
 for i,ks in enumerate(B):
  d=2*len(inds)
  for p,q in combinations(inds,2):
   d+=2*(ks[p]-1)*(ks[q]-1)
   for r,s in ((p,q),(q,p)):
    if ks[r]<2 and ks[s]>0:
     z=list(ks);z[r]+=1;z[s]-=1
     A[idx[tuple(z)],i]=(ks[r]+1)*(3-ks[s])
  A[i,i]=d
 assert G*A==A.T*G
 return A
def project(A,last):
 P=[]
 for s in range(last+1):
  Q=I.copy()
  for k in range(last+1):
   if s!=k:Q=Q*(A-k*(k+1)*I)/(s*(s+1)-k*(k+1))
  assert Q*Q==Q and Q*A==s*(s+1)*Q and G*Q==Q.T*G
  P.append(Q)
 assert sum(P,sp.zeros(n))==I
 return P
Ct=C(range(4));Pt=project(Ct,4)
Qs=[sp.zeros(n)for _ in range(4)]
for tri in combinations(range(4),3):
 for j,P in enumerate(project(C(tri),3)):Qs[j]+=P/4
assert sum(Qs,sp.zeros(n))==I
def psd(A):
 assert A==A.T
 a=[[F(x)for x in row]for row in A.tolist()];p=[]
 for i in range(len(a)):
  d=a[i][i];assert d>=0
  p.append(d)
  if d==0:
   assert all(a[i][j]==0 for j in range(i+1,len(a)));continue
  for j in range(i+1,len(a)):
   for k in range(j,len(a)):
    a[j][k]-=a[i][j]*a[i][k]/d;a[k][j]=a[j][k]
 return dict(zero=sum(x==0 for x in p),min_positive=str(min((x for x in p if x>0),default=F(0))))
forms={
 'q1 lower + energy':Qs[1]+Ct/40-sp.Rational(3,10)*I,
 'q1 conditional on tetra sectors':Qs[1]-Pt[0]-(Pt[1]+Pt[2])/4,
 'q0 upper':I/3-Qs[0],
 'q2 upper':I/4+Ct/12-Qs[2],
 'q3 upper':Ct/20-Qs[3],
}
res={}
for name,A in forms.items():res[name]=psd(G*A);print(name,res[name])
K=sp.Matrix.hstack(*Qs[1].nullspace());assert (Pt[0]+Pt[1]+Pt[2])*K==sp.zeros(n,K.cols)
res['q1_kernel_dimension']=K.cols;print('q1 kernel',K.cols)
# single-tetra q2 zero allowed C=0 (nonwin), e=-2 local accounting.
K2=sp.Matrix.hstack(*Qs[2].nullspace());assert (Ct*K2).nullspace()
print('q2 zero local C=0 witness exists')
print('RESULT',json.dumps(res,separators=(',',':')))
