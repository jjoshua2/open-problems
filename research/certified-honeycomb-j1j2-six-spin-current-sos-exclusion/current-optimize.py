import numpy as np
from itertools import combinations
from scipy.optimize import minimize_scalar
from math import sqrt
ss=np.arange(64);pat=(0,1,1,2,2,2,2,1,1,2,0,1,1,0,2)
S=np.zeros((6,3,64,64),complex)
for i in range(6):
 S[i,0,ss^(1<<i),ss]=.5;S[i,1,ss^(1<<i),ss]=.5j*(2*(ss>>i&1)-1);S[i,2,ss,ss]=.5*(2*(ss>>i&1)-1)
ors=[]
for a in range(64):
 for b in range(a,64):
  if a.bit_count()+b.bit_count()==6:ors.append((a|(b<<6),b|(a<<6)))
R=np.zeros((4096,len(ors)))
for i,(a,b) in enumerate(ors):R[a,i]=R[b,i]=1 if a==b else 1/sqrt(2)
ss2=np.arange(4096);ops={}
for i,j in combinations(range(12),2):
 f=((ss2>>i)^(ss2>>j))&1;ops[i,j]=R.T@((1-2*f)[:,None]*R/4+f[:,None]*R[ss2^(f*((1<<i)|(1<<j)))]/2)
for J in [.25,.3]:
 A=np.zeros((6,6));H=np.zeros((64,64),complex);Q=-(3*J+1/(4*J))/2*sum(ops[i,i+6]for i in range(6))
 for(i,j),k in zip(combinations(range(6),2),pat):
  w=(0,1,J)[k];A[i,j]=A[j,i]=w;H+=w*sum(S[i,a]@S[j,a]for a in range(3));Q+=w/2*(ops[i,j]+ops[i+6,j+6]-ops[i,j+6]-ops[j,i+6])
 H=H.real;Ev,V=np.linalg.eigh(H);eg=Ev[0]
 e,v=np.linalg.eigh(Q);W=(R@v[:,0]).reshape(64,64);print(J,'LIFT E',e[0]/6,flush=True)
 # O=i[A,B] with real spin-exchange bond products, rotation invariant. Correlations via exact matrix kron.
 bonds=[];names=[]
 for i,j in combinations(range(6),2):
  bonds.append(sum(S[i,a]@S[j,a]for a in range(3)).real);names.append((i,j))
 aa=np.array(ors)[:,0];bb=np.array(ors)[:,1];fac=np.where(aa==bb,1.,1/sqrt(2)); fac2=np.where(aa==bb,0.,fac); xs=[aa,bb]; fs=[fac,fac2]
 def kron_res(X):
  K=np.zeros_like(Q,dtype=complex)
  for a,f in zip(xs,fs):
   for b,g in zip(xs,fs):K+=(f[:,None]*g[None,:])*X[(a&63)[:,None],(b&63)[None,:]]*X[(a>>6)[:,None],(b>>6)[None,:]]
  return K
 Ks=[];names=[]
 for i,j in combinations(range(6),2):
  B=sum(S[i,a]@S[j,a]for a in range(3))
  Ks.append(sum(kron_res(1j*(B@S[i,a]-S[i,a]@B))for a in range(3)).real);names.append((i,j))
 for i in range(6):
  Ks.append(sum(kron_res(1j*(H@S[i,a]-S[i,a]@H))for a in range(3)).real);names.append(('H',i))
 K=np.array(Ks)
 print('CROSS',list(zip(names,np.einsum('j,ijk,k->i',v[:,0],K,v[:,0]))),flush=True)
 from scipy.optimize import minimize
 def obj(x):
  M=Q-np.einsum('i,ijk->jk',x,K);e,v=np.linalg.eigh(M);w=v[:,0];return -e[0]/6,np.einsum('j,ijk,k->i',w,K,w)/6
 sol=minimize(obj,np.zeros(len(K))+.001,jac=True,bounds=[(0,4)]*len(K),method='L-BFGS-B',options={'maxiter':80,'ftol':1e-12})
 print('OPT',-sol.fun,sol.x,flush=True)
