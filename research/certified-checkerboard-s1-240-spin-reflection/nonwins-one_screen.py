import os
os.environ['LOCAL_MATS']='localF_mats.npz';os.environ['LOCAL_BASIS']='localF_basis.npz'
from parity_mps import *
import numpy as np,itertools as it
old=np.load('evenF10x2_s0.npz');coords,W=mpo(10,2);N=len(coords);A=[old[f'A{k}']for k in range(N)]
assert [tuple((9-x,y))for x,y in coords]==coords[::-1]
# literal actual checkerboard: crossed unit squares x+y odd, all six bonds; reflect x→19−x.
V=set(it.product(range(20),range(12)));E=set()
for x,y in it.product(range(-1,20),range(-1,12)):
 if (x+y)%2!=1:continue
 S=[(x,y),(x+1,y),(x,y+1),(x+1,y+1)]
 for a,b in it.combinations(S,2):
  if a in V and b in V:E.add(frozenset((a,b)))
turn=lambda p:(19-p[0],p[1])
assert len(E)==656 and {frozenset(map(turn,e))for e in E}==E
keys=list(map(tuple,D['keys']));keys=[(int(i),t,int(k))for i,t,k in keys];perm=[]
for i,t,k in keys:
 if t=='I':v=(i,t,k)
 elif t[0]=='D':
  a,b=sorted(((i+6)%12,(int(t[1:])+6)%12));v=(a,'D'+str(b),k)
 else:v=((i+6)%12,t,k)
 perm.append(keys.index(v))
Gram=BB['Gram'];R=L.T@Gram@L[perm,:]
# proposal only, exact seed spatial deviation tiny, so this screen approximate.
print('sym defect',np.max(abs(R@R-np.eye(d))),np.max(abs(R-R.T)),np.max(abs(R@h-h@R)))
def mapA(A):return np.einsum('ij,ajb->aib',R,A,optimize=True)
Ar=[mapA(a.transpose(2,1,0))for a in reversed(A)]
Af=[flipA(a)for a in A];Afr=[flipA(a)for a in Ar]
def eval(B):
 E=np.ones((1,1,1));n=np.ones((1,1))
 for a,b,op in zip(A,B,W):E=le(E,a,b,op);n=lnorm(n,a,b)
 return n.item(),E.item()
a,b,c,d0=map(eval,[A,Af,Ar,Afr]);print('terms',a,b,c,d0)
for s in [1,-1]:
 n=a[0]+b[0]+s*(c[0]+d0[0]);e=a[1]+b[1]+s*(c[1]+d0[1]);print('parity',s,'norm',n,'E',e/n/(12*N))
print('baseline',(a[1]+b[1])/(a[0]+b[0])/(12*N))
