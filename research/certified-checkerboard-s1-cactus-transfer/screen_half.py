from itertools import product,combinations,combinations_with_replacement
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import differential_evolution,minimize
def matrix(sp,edges):
 # sp stores doubled spin; m=s_index-sp/2, all dimensions integral.
 states=[x for x in product(*(range(s+1)for s in sp)) if 2*sum(x)==sum(sp)+(sum(sp)%2)]
 ix={x:i for i,x in enumerate(states)};r=[];c=[];v=[]
 for i,x in enumerate(states):
  z=0.
  for a,b in edges:
   z+=(x[a]-sp[a]/2)*(x[b]-sp[b]/2)
   for d in (-1,1):
    y=list(x);y[a]+=d;y[b]-=d
    if 0<=y[a]<=sp[a] and 0<=y[b]<=sp[b]:
     d1=x[a]*(sp[a]-x[a]+1)if d==-1 else (x[a]+1)*(sp[a]-x[a])
     d2=x[b]*(sp[b]-x[b]+1)if d==1 else (x[b]+1)*(sp[b]-x[b])
     r.append(ix[tuple(y)]);c.append(i);v.append(np.sqrt(d1*d2)/2)
  r.append(i);c.append(i);v.append(z)
 return coo_matrix((v,(r,c)),shape=(len(states),len(states))).tocsr()
def mineig(H):
 return np.linalg.eigvalsh(H.toarray())[0]if H.shape[0]<5 else eigsh(H,k=1,which='SA',return_eigenvectors=False,tol=1e-10)[0]
# three physical arms: 3 selected central spins, two central bond types, 3 outer composite spins half/threehalf
M3=[]
for abc in combinations_with_replacement((1,3),3):
 sp=[1]*4+list(abc)
 A=matrix(sp,[(i,j)for i,j in combinations(range(3),2)])
 B=matrix(sp,[(i,3)for i in range(3)])
 C=matrix(sp,[(i,4+i) for i in range(3)])
 c=sum((a*(a+2)/4-9/4)/2 for a in abc)
 M3.append((abc,A,B,C,c))
# weighted 4 full arms
M4=[]
for abc in combinations_with_replacement((1,3),4):
 sp=[1]*4+list(abc)
 A=matrix(sp,list(combinations(range(4),2)))
 B=matrix(sp,[(i,4+i)for i in range(4)])
 c=sum((a*(a+2)/4-9/4)/2 for a in abc)
 M4.append((abc,A,B,c))
def f3(x,verbose=False):
 a,b,c=x
 if min(x)<0:return 10.
 vals=[(mineig(a*A+b*B+c*C)+d)/(a+b+3*c+3)for abc,A,B,C,d in M3]
 if verbose:print('3-arm weights',x,'sectors',vals,'minimum',min(vals),flush=True)
 return -min(vals)
def f4(x,verbose=False):
 w,u=x
 if min(x)<0:return 10.
 vals=[(mineig(w*A+u*B)+d)/(2*(w+2*u+2))for abc,A,B,d in M4]
 if verbose:print('4-arm weights',x,'sectors',vals,'minimum',min(vals),flush=True)
 return -min(vals)
f3([5,4,2],True);f4([6,2],True);f4([6.82,2.19],True)
r=minimize(f3,[5,4,2],method='Nelder-Mead',options={'maxiter':100,'xatol':1e-6});f3(r.x,True)
r=minimize(f4,[6.82,2.19],method='Nelder-Mead',options={'maxiter':100,'xatol':1e-6});f4(r.x,True)
print('screen only; registered physical lower -0.5162366279, published spinhalf crown nominal -0.549832(8); no competitive candidate')
