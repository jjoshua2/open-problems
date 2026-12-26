import numpy as np,itertools,math
from scipy.sparse import coo_matrix,kron,eye,diags
from scipy.sparse.linalg import eigsh
def block(L,a,M=12,Nup=0,Ndn=0):
 if Nup+Ndn==0:return 0
 st=[(u,d)for u in range(1<<L)for d in range(1<<L)if u.bit_count()==Nup and d.bit_count()==Ndn];idx={x:i for i,x in enumerate(st)};d=len(st);p=M+1;P=p**L
 H=np.zeros((d,d));occ=[]
 for k,(u,v)in enumerate(st):
  occ.append([((u>>i)&1)+((v>>i)&1)for i in range(L)])
  for j in range(L-1):
   b=3<<j
   if (u&b).bit_count()==1:H[k,idx[(u^b,v)]]=-a/2
   if (v&b).bit_count()==1:H[k,idx[(u,v^b)]]=-a/2
 def op(i,B):
  A=eye(1,format='csr')
  for j in range(L):A=kron(A,B if i==j else eye(p,format='csr'),format='csr')
  return A
 A=kron(coo_matrix(H),eye(P),format='csr')+kron(eye(d),diags([sum(np.unravel_index(k,(p,)*L))/3 for k in range(P)]),format='csr')
 B=diags([np.sqrt(np.arange(1,p))/3]*2,[-1,1],shape=(p,p),format='csr')
 for i in range(L):A-=kron(diags(np.array(occ)[:,i]),op(i,B),format='csr')
 if A.nnz==0:return 0
 return eigsh(A,k=1,which='SA',tol=1e-8,v0=np.ones(A.shape[0]),return_eigenvectors=False)[0]
for a in [1,.8,.6]:
 Es={}
 for L in [1,2,3]:
  E=[]
  for n in range(min(2*L,4)+1):
   e=min(block(L,a,12,u,n-u)for u in range(min(L,2)+1)if 0<=n-u<=min(L,2))
   E.append(e)
  Es[L]=np.array(E)
 print('a',a,'Es',Es,flush=True)
 for L,P in [(12,False),(16,True),(60,False)]:
  cands=[(E[j]-E[i])/(j-i)for E in Es.values()for j in range(1,len(E))for i in range(j)]
  v=[]
  for mu in cands:
   L0=(L if P else L-2)*min(Es[3]-mu*np.arange(len(Es[3])))+(0 if P else 2*min(Es[1]-mu*np.arange(len(Es[1])))+2*min(Es[2]-mu*np.arange(len(Es[2]))))+12*mu
   # residual exact free kinetic per species
   ek=sorted([-2*np.cos(2*np.pi*j/L)if P else -2*np.cos(np.pi*(j+1)/(L+1))for j in range(L)])
   v.append((L0+(1-a)*2*sum(ek[:2]),mu))
  print(L,P,max(v),flush=True)
