import numpy as np
from itertools import combinations,permutations,product
from collections import defaultdict
from math import sqrt
J=1.;c=1.
def graph(L):
 # Kagome is line graph of honeycomb. Edge labels (x,y,s) for edges from A(x,y) to B(x,y),B(x-1,y),B(x,y-1).
 d=defaultdict(list);adj=defaultdict(dict)
 for x,y,s in product(range(L),range(L),range(3)):
  v=(x,y,s);dx,dy=[(0,0),(-1,0),(0,-1)][s]
  d[x,y,0].append(v);d[(x+dx)%L,(y+dy)%L,1].append(v)
 for V in d.values():
  assert len(V)==3
  for a,b in combinations(V,2):adj[a][b]=adj[b][a]=1
 return adj
def pats(k,L=12):
 adj=graph(L);sets={frozenset([(0,0,s)])for s in range(3)}
 for _ in range(k-1):sets={S|{x}for S in sets for v in S for x in adj[v]if x not in S}
 out=set();edges=list(combinations(range(k),2))
 for S in sets:
  t=tuple(S);A=[[adj[u].get(v,0)for v in t]for u in t]
  colors=[(r.count(1),r.count(2))for r in A];bins=[[i for i in range(k)if colors[i]==b]for b in sorted(set(colors))]
  out.add(min(tuple(A[p[i]][p[j]]for i,j in edges)for pp in product(*(permutations(b)for b in bins))for p in [sum(pp,())]))
 return sorted(out),len(sets)
ss=np.arange(32)
S=np.zeros((5,3,32,32),complex)
for i in range(5):
 S[i,0,ss^(1<<i),ss]=.5;S[i,1,ss^(1<<i),ss]=.5j*(2*(ss>>i&1)-1);S[i,2,ss,ss]=.5*(2*(ss>>i&1)-1)
ors=[]
for a in range(32):
 for b in range(a,32):
  if a.bit_count()+b.bit_count()==5:ors.append((a|(b<<5),b|(a<<5)))
R=np.zeros((1024,len(ors)))
for i,(a,b) in enumerate(ors):R[a,i]=R[b,i]=1 if a==b else 1/sqrt(2)
ss2=np.arange(1024);ops={}
for i,j in combinations(range(10),2):
 f=((ss2>>i)^(ss2>>j))&1;ops[i,j]=R.T@((1-2*f)[:,None]*R/4+f[:,None]*R[ss2^(f*((1<<i)|(1<<j)))]/2)
ps,n=pats(5);J=1.
for pat in sorted(ps,key=lambda p:-sum(p)):
 A=np.zeros((5,5));H=np.zeros((32,32),complex);Q=-1.*sum(ops[i,i+5]for i in range(5))
 for(i,j),k in zip(combinations(range(5),2),pat):
  w=(0,1,1)[k];A[i,j]=A[j,i]=w;H+=w*sum(S[i,a]@S[j,a]for a in range(3));Q+=w/2*(ops[i,j]+ops[i+5,j+5]-ops[i,j+5]-ops[j,i+5])
 H=H.real;Ev,V=np.linalg.eigh(H);eg=Ev[0]
 e,v=np.linalg.eigh(Q)
 W=(R@v[:,0]).reshape(32,32);print(J,pat,'LIFT E',e[0]/5,flush=True)
 # O=i[A,B] with real spin-exchange bond products, rotation invariant. Correlations via exact matrix kron.
 bonds=[];names=[]
 for i,j in combinations(range(5),2):
  bonds.append(sum(S[i,a]@S[j,a]for a in range(3)).real);names.append((i,j))
 aa=np.array(ors)[:,0];bb=np.array(ors)[:,1];fac=np.where(aa==bb,1.,1/sqrt(2)); fac2=np.where(aa==bb,0.,fac); xs=[aa,bb]; fs=[fac,fac2]
 def kron_res(X):
  K=np.zeros_like(Q,dtype=complex)
  for a,f in zip(xs,fs):
   for b,g in zip(xs,fs):K+=(f[:,None]*g[None,:])*X[(a&31)[:,None],(b&31)[None,:]]*X[(a>>5)[:,None],(b>>5)[None,:]]
  return K
 Ks=[];names=[]
 for i,j in combinations(range(5),2):
  B=sum(S[i,a]@S[j,a]for a in range(3))
  Ks.append(sum(kron_res(1j*(B@S[i,a]-S[i,a]@B))for a in range(3)).real);names.append((i,j))
 for i in range(5):
  Ks.append(sum(kron_res(1j*(H@S[i,a]-S[i,a]@H))for a in range(3)).real);names.append(('H',i))
 K=np.array(Ks)
 
 from scipy.optimize import minimize
 def obj(x):
  M=Q-np.einsum('i,ijk->jk',x,K);e,v=np.linalg.eigh(M);w=v[:,0];return -e[0]/5,np.einsum('j,ijk,k->i',w,K,w)/5
 sol=minimize(obj,np.zeros(len(K))+.001,jac=True,bounds=[(0,4)]*len(K),method='L-BFGS-B',options={'maxiter':80,'ftol':1e-12})
 x=np.rint(sol.x*1000)/1000;print('OPT',-sol.fun,'ROUND',np.linalg.eigvalsh(Q-np.einsum('i,ijk->jk',x,K))[0]/5,'COEFF',x.tolist(),flush=True)
