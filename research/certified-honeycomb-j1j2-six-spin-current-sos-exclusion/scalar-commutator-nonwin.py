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
  K=np.zeros_like(Q)
  for a,f in zip(xs,fs):
   for b,g in zip(xs,fs):K+=(f[:,None]*g[None,:])*X[(a&63)[:,None],(b&63)[None,:]]*X[(a>>6)[:,None],(b>>6)[None,:]]
  return K
 Xs=[]
 for i,j in combinations(range(len(bonds)),2):
  X=bonds[i]@bonds[j]-bonds[j]@bonds[i]
  if not np.any(X):continue
  cross=-np.trace(W.T@X@W@X.T);Xs.append((cross,i,j,X))
 Xs.sort(key=lambda t:t[0]);print('XS',[(x,names[i],names[j])for x,i,j,X in Xs[:8]],flush=True)
 # symmetry-neutral sums: all negative-correlation terms weighted equally, and several strongest.
 for k in (1,6,18,len(Xs)):
  K=np.zeros_like(Q)
  for x,i,j,X in Xs[:k]:K-=kron_res(X)
  sol=minimize_scalar(lambda t:-np.linalg.eigvalsh(Q-t*K)[0]/6,bounds=(0,8),method='bounded',options={'xatol':1e-4})
  print('BEST',k,sol.x,-sol.fun,flush=True)
