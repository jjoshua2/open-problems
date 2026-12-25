import numpy as np,os,json,sys
from pathlib import Path
os.environ['LOCAL_MATS']='localF_mats.npz';os.environ['LOCAL_BASIS']='localF_basis_gram.npz';os.environ['GRAPH']='graph33.json'
import local
from parity_mps import *
old=np.load('evenF3x3_s0.npz');coords,W=mpo(*graph['shape']);N=len(coords);A=[old[f'A{k}']for k in range(N)]
# exact rotation on physical local full states; same seed q needn't be invariant.
q=np.load('seed_q.npy').astype(float);rawA=local.raw(q,local.getkeys('F'))
# local numerical basis uses raw columns divided by stored norms, q normalized before raw.
norms=np.load('localF_mats.npz')['norms'];B=rawA/np.linalg.norm(q)@(L/norms[:,None])
assert np.max(abs(B.T@B-np.eye(d)))<1e-5
word=np.arange(65536,dtype=np.int64);rot=np.zeros_like(word)
for i in range(16):rot|=((word>>i)&1)<<(15-i)
R=B[rot,:]
G0=B.T@R;HR=B.T@local.H(R)/20
PR={(i,t):B.T@local.apply(R,i,t)for i in local.ext for t in 'ZPM'}
# verify geometry 180 invariance independently all internal and crossing (finite open).
sites=[(4*x+i,4*y+j)for x,y in coords for i,j in local.sites]
edge={frozenset((a,b)):local.weight(a,b)for a,b in __import__('itertools').combinations(sites,2)if local.weight(a,b)}
turn=lambda p:(11-p[0],13-p[1])
assert all(edge[frozenset(map(turn,e))]==v for e,v in edge.items())
# Build variant mixed local MPO, metric cross used for identity transfers.
def mixed_mpo(G,H,PP):
 terms=[]
 for a,b,i,j,w in graph['links']:
  for t,u,f in [('Z','Z',1),('P','M',2),('M','P',2)]:terms.append((a,b,PP[i,t]*w*f/20,PP[j,u]))
 cuts=[(['s']if k==0 else ['e']if k==N else ['s','e']+[j for j,(a,b,M,Nmat)in enumerate(terms)if a<k<=b])for k in range(N+1)]
 out=[]
 for k in range(N):
  a={x:i for i,x in enumerate(cuts[k])};b={x:i for i,x in enumerate(cuts[k+1])};T=[]
  if 's'in a and 's'in b:T.append((a['s'],b['s'],G))
  if 'e'in a and 'e'in b:T.append((a['e'],b['e'],G))
  T.append((a['s'],b['e'],H))
  for j,(i,l,M,Nmat)in enumerate(terms):
   if k==i:T.append((a['s'],b[j],M))
   elif k==l:T.append((a[j],b['e'],Nmat))
   elif i<k<l:T.append((a[j],b[j],G))
  out.append((len(a),len(b),T))
 return out
def eval(BB,W,G):
 E=np.ones((1,1,1));n=np.ones((1,1))
 for a,b,op in zip(A,BB,W):
  E=le(E,a,b,op)
  n=np.einsum('uiv,ux,ij,xjy->vy',a,n,G,b,optimize=True)
 return n.item(),E.item()
Rmat=mixed_mpo(G0,HR,PR);Ar=[a.transpose(2,1,0)for a in reversed(A)]
f=[flipA(a)for a in A];fr=[flipA(a)for a in Ar]
a,b,c,d0=eval(A,W,np.eye(d)),eval(f,W,np.eye(d)),eval(Ar,Rmat,G0),eval(fr,Rmat,G0)
print('terms',a,b,c,d0)
for s in [1,-1]:
 n=a[0]+b[0]+s*(c[0]+d0[0]);e=a[1]+b[1]+s*(c[1]+d0[1]);print('projection parity',s,'norm',n,'E',e/n/(16*N))
print('baseline',(a[1]+b[1])/(a[0]+b[0])/(16*N))
