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
ss=np.arange(64)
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
ps,n=pats(6);J=1.
for pat in [(0,0,0,1,1,0,1,0,1,1,1,0,0,0,0)]:
 A=np.zeros((6,6));H=np.zeros((64,64),complex);Q=-1.*sum(ops[i,i+6]for i in range(6))
 for(i,j),k in zip(combinations(range(6),2),pat):
  w=(0,1,1)[k];A[i,j]=A[j,i]=w;H+=w*sum(S[i,a]@S[j,a]for a in range(3));Q+=w/2*(ops[i,j]+ops[i+6,j+6]-ops[i,j+6]-ops[j,i+6])
 H=H.real;Ev,V=np.linalg.eigh(H);eg=Ev[0]
 e,v=np.linalg.eigh(Q)
 W=(R@v[:,0]).reshape(64,64);print(J,pat,'LIFT E',e[0]/6,flush=True)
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
 Vs=[];Ks=[];names=[]
 for i,j in combinations(range(6),2):
  B=sum(S[i,a]@S[j,a]for a in range(3))
  V=[1j*(B@S[i,a]-S[i,a]@B)for a in range(3)];Vs.append(V);Ks.append(sum(kron_res(X)for X in V).real);names.append((i,j))
 for i in range(6):
  V=[1j*(H@S[i,a]-S[i,a]@H)for a in range(3)];Vs.append(V);Ks.append(sum(kron_res(X)for X in V).real);names.append(('H',i))
 # additional scalar chiralities i[bond,bond] and two-current pair sums/diffs.
 for i,j in combinations(range(6),2):
  for k in range(j+1,6):
   X=1j*(bonds[list(combinations(range(6),2)).index((i,j))]@bonds[list(combinations(range(6),2)).index((i,k))]-bonds[list(combinations(range(6),2)).index((i,k))]@bonds[list(combinations(range(6),2)).index((i,j))]);Ks.append(kron_res(X).real);names.append(('scalar',i,j,k))
 # generate shared-center pair-current combinations, both signs.
 for i,j in combinations(range(15),2):
  if not(set(names[i])&set(names[j])):continue
  for sign in (-1,1):
   V=[a+sign*b for a,b in zip(Vs[i],Vs[j])];Ks.append(sum(kron_res(X)for X in V).real);names.append(('pair',i,j,sign))
 K=np.array(Ks)
 
 from scipy.optimize import minimize
 def obj(x):
  M=Q-np.einsum('i,ijk->jk',x,K);e,v=np.linalg.eigh(M);w=v[:,0];return -e[0]/6,np.einsum('j,ijk,k->i',w,K,w)/6
 sol=minimize(obj,np.zeros(len(K))+.001,jac=True,bounds=[(0,4)]*len(K),method='L-BFGS-B',options={'maxiter':80,'ftol':1e-12})
 x=np.rint(sol.x*1000)/1000;print('OPT',-sol.fun,'ROUND',np.linalg.eigvalsh(Q-np.einsum('i,ijk->jk',x,K))[0]/6,'COEFF',[(n,float(v))for n,v in zip(names,x)if v],flush=True)
