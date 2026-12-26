import numpy as np,itertools,math,json
from scipy.sparse import coo_matrix,kron,eye,diags
from scipy.sparse.linalg import eigsh
DATA=json.loads("[{\"id\":\"HubbardHolstein/chain_32_A_e32_U0.4_w0.5_g0.5\",\"p\":{\"t\":1,\"U\":0.4,\"w\":0.5,\"g\":0.5,\"spinless\":false,\"N_up\":16,\"N_dn\":16}},{\"id\":\"HubbardHolstein/chain_32_A_e32_U0.4_w0.5_g0.612372\",\"p\":{\"t\":1,\"U\":0.4,\"w\":0.5,\"g\":0.612372435696,\"spinless\":false,\"N_up\":16,\"N_dn\":16}},{\"id\":\"HubbardHolstein/chain_32_A_e32_U0.8_w0.5_g0.591608\",\"p\":{\"t\":1,\"U\":0.8,\"w\":0.5,\"g\":0.59160797831,\"spinless\":false,\"N_up\":16,\"N_dn\":16}},{\"id\":\"HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.353553\",\"p\":{\"t\":1,\"U\":0.025,\"w\":0.5,\"g\":0.353553390593,\"spinless\":false,\"N_up\":16,\"N_dn\":16}},{\"id\":\"HubbardHolstein/chain_32_A_e32_U1.6_w0.5_g0.353553\",\"p\":{\"t\":1,\"U\":1.6,\"w\":0.5,\"g\":0.353553390593,\"spinless\":false,\"N_up\":16,\"N_dn\":16}},{\"id\":\"HubbardHolstein/chain_32_A_e32_U1_w5_g2.23607\",\"p\":{\"t\":1,\"U\":1,\"w\":5,\"g\":2.2360679775,\"spinless\":false,\"N_up\":16,\"N_dn\":16}}]")
def make(L,M=7):
 p=M+1;P=p**L
 def op(i,B):
  A=eye(1,format='csr')
  for j in range(L):A=kron(A,B if i==j else eye(p,format='csr'),format='csr')
  return A
 B=diags([np.sqrt(np.arange(1,p))]*2,[-1,1],shape=(p,p),format='csr');ions=[op(i,B)for i in range(L)]
 N=[op(i,diags(np.arange(p)))for i in range(L)]
 data=[]
 for u in range(L+1):
  for d in range(u,L+1):
   if u+d>L:continue
   st=[(x,y)for x in range(1<<L)for y in range(1<<L)if x.bit_count()==u and y.bit_count()==d];idx={x:i for i,x in enumerate(st)};D=len(st);T=np.zeros((D,D));occ=np.zeros((D,L));dou=np.zeros((D,L))
   for k,(x,y)in enumerate(st):
    for j in range(L):
     a=(x>>j)&1;b=(y>>j)&1;occ[k,j]=a+b;dou[k,j]=a*b
    for j in range(L-1):
     k0=3<<j
     if (x&k0).bit_count()==1:T[k,idx[(x^k0,y)]]=-.5
     if (y&k0).bit_count()==1:T[k,idx[(x,y^k0)]]=-.5
   data.append((u,d,kron(coo_matrix(T),eye(P),format='csr'),[kron(diags(dou[:,j]-occ[:,j]/2),eye(P),format='csr')for j in range(L)],[kron(eye(D),N[j],format='csr')for j in range(L)],[kron(diags(occ[:,j]-1),ions[j],format='csr')for j in range(L)]))
 return data
D=make(3)
def calc(U,w,g,a,mid):
 ws=[(1-mid)/2,mid,(1-mid)/2];best=(1e9,None)
 for u,d,T,UE,N,G in D:
  A=a*T
  for j in range(3):A=A+ws[j]*(U*UE[j]+w*N[j]+g*G[j])
  e=eigsh(A,k=1,which='SA',tol=1e-7,maxiter=1000,return_eigenvectors=False)[0]
  if e<best[0]:best=e,(u,d)
 return best
L=32;T0=2*sum(sorted([-2*np.cos((2*j+1)*np.pi/L)for j in range(L)])[:L//2])/L

from scipy.optimize import minimize
for q in DATA:
 U,w,g=(q['p'][x]for x in ['U','w','g'])
 def f(x):
  a,mid=x;e,sec=calc(U,w,g,a,mid);return -(e+U/2-g*g/w+(1-a)*T0)
 r=minimize(f,[.6,.6],bounds=[(0,1),(.05,.95)],method='Nelder-Mead',options={'maxiter':40,'xatol':1e-4,'fatol':1e-5})
 a,mid=r.x;e,sec=calc(U,w,g,a,mid)
 print(q['id'],'OPT',a,mid,-r.fun,'local',e+g*g/w,'sector',sec,flush=True)
