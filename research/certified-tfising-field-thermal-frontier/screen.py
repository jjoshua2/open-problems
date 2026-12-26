import numpy as np
from itertools import product,combinations
from scipy.linalg import eigh
# d2 parity block via global spin flip and two reflection characters.
def data(X,Y,h=3.04438):
 n=X*Y;P=list(product(range(X),range(Y)));root=[P.index((i,j))for i in [(X-1)//2,X//2]for j in [(Y-1)//2,Y//2]];root=sorted(set(root))
 E=[(i,j)for i,j in combinations(range(n),2)if sum(abs(P[i][a]-P[j][a])for a in (0,1))==1];deg=[4-sum(i in e for e in E)for i in range(n)]
 z=np.array([[1-2*(b>>i&1)for i in range(n)]for b in range(1<<n)],dtype=np.int8)
 # orbit of bit masks under F and reflections.
 perms=[[P.index((X-1-x if rx else x,Y-1-y if ry else y))for x,y in P]for rx,ry in product([0,1],repeat=2)]
 d=1<<n;ops=[]
 for f,pr in product([0,1],range(4)):
  ops.append(np.array([sum((b>>i&1)<<pi for i,pi in enumerate(perms[pr]))^((d-1)if f else 0)for b in range(d)],np.int32))
 O=np.stack(ops);seen=set();orbits=[]
 for b in range(d):
  if b in seen:continue
  orb=O[:,b];ss=set(orb.tolist());seen|=ss;orbits.append((b,orb))
 return P,E,deg,z,root,O,orbits
def reps(O,orbits,char):
 d=O.shape[1];ix=np.full(d,-1,dtype=int);sg=np.zeros(d,dtype=int);R=[];sizes=[]
 ch=np.array([(-1)**sum(a*b for a,b in zip(c,char))for c in product([0,1],repeat=3)])
 for b,orb in orbits:
  v={};ok=True
  for t,s in zip(orb,ch):
   if t in v and v[t]!=s:ok=False;break
   v[t]=s
  if not ok:continue
  assert v[b]==1
  i=len(R);R.append(b);sizes.append(len(v))
  for t,s in v.items():ix[t]=i;sg[t]=s
 return np.array(R),np.array(sizes),ix,sg
if __name__=='__main__':
 for X,Y in [(3,4)]:
  P,E,deg,z,root,O,orbits=data(X,Y);n=len(P);d=1<<n
  for h in [2,3,3.5,4]:
   Ts=[.25,.5,.75,1,1.2,1.5,1.7,1.8,2,2.2,2.4,2.6];Z=np.zeros((len(Ts),));Q=np.zeros((len(Ts),))
   shift=n*h+len(E)
   for c in product([0,1],repeat=2):
    def block(f):
     R,sizes,ix,sg=reps(O,orbits,(f,*c));A=np.zeros((len(R),len(R)))
     diag=sum(z[:,i]*z[:,j]for i,j in E);A[np.arange(len(R)),np.arange(len(R))]=diag[R]
     for i,b in enumerate(R):
      for k in range(n):
       t=b^(1<<k);j=ix[t]
       if j>=0:A[i,j]+=h*sg[t]*np.sqrt(sizes[i]/sizes[j])
     assert np.max(abs(A-A.T))<1e-9
     ev,V=eigh(A,overwrite_a=True,check_finite=False);return R,sizes,ix,sg,ev-shift,V
    R0,s0,ix0,sg0,e0,V0=block(0);R1,s1,ix1,sg1,e1,V1=block(1)
    common=[(i,ix1[b],b)for i,b in enumerate(R0)if ix1[b]>=0]
    i,j,b=map(np.array,zip(*common));assert np.all(s0[i]==s1[j])
    Zm=(V0[i,:].T*(z[b][:,root].mean(1)))@V1[j,:]
    Wm=(V0[i,:].T*(z[b]@np.array(deg)))@V1[j,:]
    for k,T in enumerate(Ts):
     w0=np.exp(e0/T);w1=np.exp(e1/T);da=e0[:,None]-e1[None,:];dw=w0[:,None]-w1[None,:]
     with np.errstate(divide='ignore',invalid='ignore'):g=np.where(np.abs(da)>1e-10,dw/da,(w0[:,None]+w1[None,:])/(2*T))
     Z[k]+=sum(w0)+sum(w1);Q[k]+=2*np.sum(g*Zm*Wm)
    print('block',X,Y,c,len(R0),len(R1),flush=True)
   print('q',X,Y,h,list(zip(Ts,Q/Z)),flush=True)
