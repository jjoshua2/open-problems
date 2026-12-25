
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import numpy as np,json,time,sys
p=Path("qmbl_checkerboard_s1_stateclass")
d=json.loads((p/"field_grid_tight.json").read_text());D=d["D"];assert D==1024
V={tuple(x):int(y)-10000 for x,y in d["values"]};assert len(V)==len(d["values"])
L={(tuple(a),tuple(b)) for a,b in d["done"]};assert len(L)==len(d["done"])
todo=[((0,0,0,-2*D,0,0),(4*D,2*D,2*D,2*D,2*D,2*D))]
accepted=set();needed=set();discarded=0;slack=None
while todo:
 lo,hi=todo.pop();assert all(a<b for a,b in zip(lo,hi))
 # minimum norm over each axis exactly, with signed intervals crossing zero.
 mn=lambda i: 0 if lo[i]<=0<=hi[i] else min(lo[i]**2,hi[i]**2)
 if mn(1)+mn(2)>4*D*D or sum(mn(i)for i in (3,4,5))>4*D*D:
  discarded+=1;continue
 if (lo,hi) in L:
  assert (lo,hi) not in accepted;accepted.add((lo,hi))
  corners={tuple(hi[i]if ((bits>>i)&1)else lo[i]for i in range(6))for bits in range(64)}
  assert len(corners)==64;needed|=corners
  # exact stronger test no floating tolerance.
  a=F(min(V[v]for v in corners),10**7)+F(1,500)-F(sum((b-a)**2 for a,b in zip(lo,hi)),8*D*D)
  assert a>=0
  slack=a if slack is None else min(slack,a);continue
 # longest interval, first tied index; verify each integer subdivision positive
 widths=[b-a for a,b in zip(lo,hi)];k=widths.index(max(widths));m=(lo[k]+hi[k])//2;assert lo[k]<m<hi[k]
 aa=list(lo);bb=list(hi);aa[k]=m;bb[k]=m
 todo.extend([(lo,tuple(bb)),(tuple(aa),hi)])
assert accepted==L and needed<=V.keys()
print("ALT cover",len(accepted),len(needed),discarded,"min slack",slack,flush=True)
# Independently construct exact congruence matrix actions from physical site basis.
words=list(product(range(3),repeat=4));idx={x:i for i,x in enumerate(words)};N=len(words);assert N==81
def local(k,d):
 if k=="g":return [(d,(1,2,1)[d])]
 if k=="z":return [(d,(1,0,-1)[d])]
 if k=="x":return [(x,1) for x in [d-1,d+1] if 0<=x<3]
 if k=="y":return [(x,x-d) for x in [d-1,d+1] if 0<=x<3]
 raise ValueError(k)
def mat(choices):
 A=np.zeros((N,N),np.int64)
 for j,w in enumerate(words):
  for z in product(*(local(choices.get(i,"g"),d)for i,d in enumerate(w))):
   r=idx[tuple(a for a,b in z)];v=1
   for a,b in z:v*=b
   A[r,j]+=v
 return A
I=mat({})
H=sum(mat({i:"x",j:"x"})-mat({i:"y",j:"y"})+mat({i:"z",j:"z"})for i,j in [(0,1),(1,2),(2,3),(3,0)])
T=sum(mat({i:"z"})for i in range(4))
Ax=mat({0:"x"})-mat({2:"x"});Az=mat({0:"z"})-mat({2:"z"})
Bx=mat({1:"x"})-mat({3:"x"});By=mat({1:"y"})-mat({3:"y"});Bz=mat({1:"z"})-mat({3:"z"})
Ops=[T,Ax,Az,Bx,np.zeros_like(I),Bz]
assert all(np.array_equal(A,A.T)for A in [I,H,*Ops]) and np.array_equal(By,-By.T)
# Exact C common denominator; directly verify rational residual S²R−C F F†
# using arbitrary Python integers, no element rounding/reserve.
C=2*D*D*10**7;S=2**25;S2=S*S;limit=2**63-1
Ib=I.astype(object);Hb=H.astype(object);Ob=[A.astype(object)for A in Ops];Yb=By.astype(object)
minmargin=None;maxrow=0;t=time.time()
for count,z in enumerate(sorted(needed)):
 x=tuple(map(int,z));coef=6*C+sum(a*a for a in x)*10**7-V[z]*(2*D*D)
 R=Hb*C+coef*Ib-sum(a*(C//D)*O for a,O in zip(x,Ob));J=-x[4]*(C//D)*Yb
 assert max(abs(int(a))for a in R.flat)<2**63 and max(abs(int(a))for a in J.flat)<2**63
 A=R.astype(float)/C+1j*J.astype(float)/C
 # proposal only
 P=np.linalg.cholesky(A-.00025*np.eye(N))
 U=np.rint(P.real*S).astype(np.int64);W=np.rint(P.imag*S).astype(np.int64)
 row=max(sum(int(a)**2+int(b)**2 for a,b in zip(u,w))for u,w in zip(U,W));assert row<=limit
 G=U@U.T+W@W.T;K=W@U.T-U@W.T
 assert np.array_equal(G,G.T)and np.array_equal(K,-K.T)
 # bypass rounding entirely; exact integer diagonal dominance with real/imag L1 upper.
 dR=R*S2-C*G.astype(object);dJ=J*S2-C*K.astype(object)
 assert np.array_equal(dR,dR.T)and np.array_equal(dJ,-dJ.T)
 M=min(int(dR[i,i])-sum(abs(int(dR[i,j]))+abs(int(dJ[i,j]))for j in range(N)if j!=i)for i in range(N))
 assert M>=0,(z,M)
 minmargin=M if minmargin is None else min(M,minmargin);maxrow=max(maxrow,row)
 if count%1000==0:print("ALT vertex",count,"scaled margin/C",M//C,"seconds",time.time()-t,flush=True)
print("ALT direct rational complex PSD PASS",len(needed),"minmargin",minmargin,"margin/C",minmargin//C,"max row",maxrow,"seconds",time.time()-t,flush=True)
