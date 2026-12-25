import numpy as np,json
from scipy.linalg import eigh
from itertools import product
from pathlib import Path
from collections import defaultdict
from prior_screen import D
import ring_density as rd
inp=np.load('witness_half.npz')
V0=inp['v'].astype(float)/2**20;C=inp['c'].astype(float)/2**20;M=inp['M'].astype(int);R=[tuple(x)for x in inp['R']];K=len(M)
# select dominant 20 ring basis modes by mean marginal probability, preserve flip pair
score=sum(np.sum(C*C,axis=tuple(j for j in range(4)if j!=i))for i in range(4))
perm=inp['j'];sel=[]
for i in np.argsort(score)[::-1]:
 if i in sel:continue
 cand=[int(i)]+([int(perm[i])]if perm[i]!=i else [])
 if len(sel)+len(cand)>20:continue
 sel.extend(cand)
 if len(sel)>=20:break
sel=sorted(sel);V0=V0[:,sel];C=C[np.ix_(*[sel]*4)];M=M[sel];K=len(sel)
G=V0.T@V0
# orthogonalize each magnetization block independently to retain exact sector selection
rt=np.zeros_like(G);inv=np.zeros_like(G)
for s in sorted(set(M)):
 idx=np.flatnonzero(M==s);e,U=eigh(G[np.ix_(idx,idx)]);assert min(e)>0
 rt[np.ix_(idx,idx)]=(U*np.sqrt(e))@U.T;inv[np.ix_(idx,idx)]=(U/np.sqrt(e))@U.T
V=V0@inv
def action(A,T,axis):return np.moveaxis(np.tensordot(A,T,axes=(1,axis)),0,axis)
for i in range(4):C=action(rt,C,i)
C/=np.linalg.norm(C)
_,Hr,z,p=rd.operators(2,6);H=V.T@Hr@V
Z=[V.T@a@V for a in z];P=[V.T@a@V for a in p]
msum=np.zeros([K]*4,dtype=np.int64)
for i in range(4):sh=[1]*4;sh[i]=K;msum+=M.reshape(sh)
assert np.max(abs(C[msum!=0]))<1e-14
C[msum!=0]=0
ix={r:i for i,r in enumerate(R)}
def graph(rings):
 loc={r:i for i,r in enumerate(rings)};E=[]
 for i,(x,y) in enumerate(rings):
  for k,(dx,dy) in enumerate(D[:3]):
   p=(x+dx,y+dy)
   if p in loc:E.append((i,loc[p],k))
 return E
internal=graph(R);assert len(internal)==5
def Happly(T):
 W=np.zeros_like(T)
 for i in range(4):W+=action(H,T,i)
 for i,j,k in internal:
  a=Z[k]+Z[(k+1)%6];b=Z[(k+3)%6]+Z[(k+4)%6];c=P[k]+P[(k+1)%6];d=P[(k+3)%6]+P[(k+4)%6]
  W+=action(a,action(b,T,j),i)+.5*action(c,action(d.T,T,j),i)+.5*action(c.T,action(d,T,j),i)
 return W
def seam(ax):
 rings=R+[tuple(r[k]+(2 if k==ax else 0)for k in range(2))for r in R];E=graph(rings);S=[]
 for i,j,k in E:
  if i//4==j//4:continue
  if i>=4:i,j,k=j,i,(k+3)%6
  S.append((i,j-4,k))
 assert len(E)==13 and len(S)==3
 return S
def op(T,i,k,s):
 a=Z[k]+Z[(k+1)%6] if s==0 else P[k]+P[(k+1)%6]
 if s==-1:a=a.T
 return action(a,T,i)
def factors(S,relax):
 out={}
 for s in (-1,0,1):
  X=np.column_stack([op(C,i,k,s).ravel()for i,k in S]+([C.ravel()] if s==0 else []))
  X[msum.ravel()!=s]=0
  U,e,W=np.linalg.svd(X,full_matrices=False);A=U[:,e>1e-10]
  if relax:
   Y=np.column_stack([Happly(a.reshape([K]*4)).ravel()for a in A.T]);Y-=A@(A.T@Y)
   u,sv,v=np.linalg.svd(Y,full_matrices=False);A=np.column_stack([A,u[:,:min(relax,int(sum(sv>1e-10)))]])
  out[s]=A
 return out
def screen(ax,relax):
 S=seam(ax);A=factors(sorted({(i,k)for i,j,k in S}),relax);B=factors(sorted({(j,(k+3)%6)for i,j,k in S}),relax)
 ks=[(s,-s)for s in A];dim=sum(A[s].shape[1]*B[t].shape[1]for s,t in ks);Hmat=np.zeros((dim,dim));off={};c=0
 for s,t in ks:
  a,b=A[s],B[t];na,nb=a.shape[1],b.shape[1];off[s,t]=slice(c,c+na*nb);c+=na*nb
  ha=a.T@np.column_stack([Happly(v.reshape([K]*4)).ravel()for v in a.T]);hb=b.T@np.column_stack([Happly(v.reshape([K]*4)).ravel()for v in b.T])
  Hmat[off[s,t],off[s,t]]=np.kron(ha,np.eye(nb))+np.kron(np.eye(na),hb)
 for s,t in ks:
  for i,j,k in S:
   for delta in(-1,0,1):
    ss,tt=s+delta,t-delta
    if (ss,tt)not in off:continue
    ma=A[ss].T@np.column_stack([op(v.reshape([K]*4),i,k,delta).ravel()for v in A[s].T])
    mb=B[tt].T@np.column_stack([op(v.reshape([K]*4),j,(k+3)%6,-delta).ravel()for v in B[t].T])
    Hmat[off[ss,tt],off[s,t]]+=(1 if delta==0 else .5)*np.kron(ma,mb)
 assert np.max(abs(Hmat-Hmat.T))<1e-7
 e,w=eigh(Hmat,subset_by_index=[0,0]);print('8R PAIR',ax,relax,dim,float(e[0]/48),flush=True)
 return e,w
for ax in (0,1):screen(ax,0)
