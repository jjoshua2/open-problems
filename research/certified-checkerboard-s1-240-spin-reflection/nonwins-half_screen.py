import numpy as np,os,json,sys,itertools as it
os.environ['LOCAL_MATS']='localF_mats.npz';os.environ['LOCAL_BASIS']='localF_basis.npz';os.environ['GRAPH']='graph33.json'
import local
from mps_grouped import *
old=np.load('cbF333x3_chi32_s1.npz');coords,W=mpo(3,3);N=len(coords);A=[old[f'A{k}']for k in range(N)]
assert [tuple((2-x,2-y))for x,y in coords]==[tuple(p)for p in coords[::-1]]
V=set(it.product(range(12),range(12)));E={frozenset((a,b))for a,b in it.combinations(sorted(V),2)if local.weight(a,b)}
turn=lambda p:(11-p[0],11-p[1]);assert len(E)==384 and {frozenset(map(turn,e))for e in E}==E
# Rebuild local numeric physical basis exactly via source raw integer q and old transformation; literal physical rotation, not a seed symmetry assumption.
keys=local.getkeys('F');q=np.load('seed_q.npy').astype(float);raw=local.raw(q/np.linalg.norm(q),keys);norms=D['norms'];B=raw@(L/norms[:,None])
assert np.max(abs(B.T@B-np.eye(d)))<1e-6
word=np.arange(65536,dtype=np.int64);rot=np.zeros_like(word)
for i in range(16):rot|=((word>>i)&1)<<(15-i)
R=B[rot,:];G=B.T@R;HR=B.T@local.H(R)/4
PR={(i,t):B.T@local.apply(R,i,t)for i in local.ext for t in 'ZPM'}
F=B.T@B[::-1,:]
def flip(A):return np.einsum('ij,ajb->aib',F,A,optimize=True)
def mixed_mpo(G,H,PP):
 terms=[]
 for a,b,i,j,w in graph['links']:
  for t,u,f in [('Z','Z',1),('P','M',2),('M','P',2)]:terms.append((a,b,PP[i,t]*w*f/4,PP[j,u]))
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
def le(E,A,C,W):
 dl,dr,terms=W;out=np.zeros((A.shape[2],dr,C.shape[2]))
 for l,r,M in terms:out[:,r,:]+=np.einsum('uiv,ux,ij,xjy->vy',A,E[:,l,:],M,C,optimize=True)
 return out
def ev(B,W,G):
 E=np.ones((1,1,1));n=np.ones((1,1))
 for a,b,op in zip(A,B,W):
  E=le(E,a,b,op);n=np.einsum('uiv,ux,ij,xjy->vy',a,n,G,b,optimize=True)
 return n.item(),E.item()
Ar=[a.transpose(2,1,0)for a in reversed(A)];Af=[flip(a)for a in A];Afr=[flip(a)for a in Ar];WR=mixed_mpo(G,HR,PR)
a,b,c,d0=ev(A,W,np.eye(d)),ev(Af,W,np.eye(d)),ev(Ar,WR,G),ev(Afr,WR,G)
print('terms',a,b,c,d0)
for s in [1,-1]:
 n=a[0]+b[0]+s*(c[0]+d0[0]);e=a[1]+b[1]+s*(c[1]+d0[1]);print('parity',s,'norm',n,'E',e/n/(16*N))
print('baseline',(a[1]+b[1])/(a[0]+b[0])/(16*N))
