import numpy as np
from itertools import product
def geometry(L,M,kind):
 if kind=='hex':
  n=12;key=lambda x,y:((4*x+2*y)%12,(-2*x+2*y)%12)
 else:
  n=L*M;key=lambda x,y:(x%L,y%M)
 reps={key(x,y):(x,y)for x,y in product(range(n),repeat=2)}
 assert len(reps)==n
 X=sorted(reps);ix={s:i for i,s in enumerate(X)}
 bonds=[]
 for i,k in enumerate(X):
  x,y=reps[k]
  for col,(dx,dy) in enumerate(((1,0),(0,1),(0,0))):
   j=ix[key(x-dx,y-dy)]
   bonds.append((i,j,col))
 assert len(set((i,j)for i,j,c in bonds))==3*n
 # tree gauge fix spanning connected 2n graph
 parent=list(range(2*n))
 def root(i):
  while i!=parent[i]:i=parent[i]
  return i
 tree=[];extra=[]
 for i,j,c in bonds:
  a,b=root(i),root(n+j)
  if a!=b:parent[a]=b;tree.append((i,j,c))
  else:extra.append((i,j,c))
 assert len(tree)==2*n-1 and len(extra)==n+1
 # plaquette cycle: A(x,y)->B(x-1,y)->A(x-1,y+1)->B(x-1,y+1)->A(x,y+1)->B(x,y)-> A(x,y)
 pla=[]
 # use 6-step distinct cycles from graph; short winding loops in 3x4 need explicit hex coordinates.
 for k in X:
  x,y=reps[k]
  a=[ix[key(x,y)],ix[key(x-1,y+1)],ix[key(x,y+1)]]
  b=[ix[key(x-1,y)],ix[key(x-1,y+1)],ix[key(x,y)]]
  edges=[(a[t],b[t])for t in range(3)]+[(a[(t+1)%3],b[t])for t in range(3)]
  # actual chosen displacement: A(x-1,y+1) -> B(x-1,y) yes.
  assert len(set(a))==len(set(b))==3 and all((i,j)in set((u,v)for u,v,c in bonds)for i,j in edges)
  pla.append(edges)
 # local D ordering, gauge pair orientation A then B, c final pairs A_i B_i.
 order=[4*i+c for i,j,c in bonds for _ in (0,)] # build actual permutation separately
 order=[k for i,j,c in bonds for k in (4*i+c,4*(n+j)+c)]+[k for i in range(n) for k in (4*i+3,4*(n+i)+3)]
 assert sorted(order)==list(range(8*n))
 sign=(-1)**sum(a>b for t,a in enumerate(order)for b in order[t+1:])
 return n,bonds,tree,extra,pla,sign
from fractions import Fraction as F
from math import isqrt
D=1<<19
def ceilingsqrt(x):
 # floats only propose integer sqrt; certify by repair all entries
 assert int(x.max(initial=0))<2**62
 y=np.ceil(np.sqrt(x.astype(float))).astype(np.int64)
 while np.any(((y-1)*(y-1)>=x)&(y>0)):y-=((y-1)*(y-1)>=x)&(y>0)
 while np.any(y*y<x):y+=(y*y<x)
 assert np.all(y*y>=x)
 assert np.all((y==0)|((y-1)*(y-1)<x))
 return y
def det_bareiss(B):
 A=[[int(x)for x in row]for row in B];n=len(A);prev=1;sg=1
 for k in range(n-1):
  if A[k][k]==0:
   p=next((j for j in range(k+1,n)if A[j][k]),None)
   if p is None:return 0
   A[k],A[p]=A[p],A[k];sg=-sg
  q=A[k][k]
  for i in range(k+1,n):
   for j in range(k+1,n):
    a=A[i][j]*q-A[i][k]*A[k][j]
    assert a%prev==0
    A[i][j]=a//prev
  for i in range(k+1,n):A[i][k]=0
  prev=q
 return sg*A[-1][-1]
def certified_batch(B):
 n=B.shape[1]
 assert n<=16 and np.max(np.abs(B))<=1
 U,s,V=np.linalg.svd(B.astype(float)); qr=np.rint(U*D).astype(np.int64); sr=np.maximum(0,np.rint(s*D)).astype(np.int64); vr=np.rint(V*D).astype(np.int64)
 # Uniform integer multiplication overflow guard before exact products.
 assert np.max(np.abs(qr))<=D and np.max(np.abs(vr))<=D and np.max(sr)<=3*D
 assert n*3*D**3+D**3<2**63
 # Rank-one reconstruction, exact residual rounded UP entrywise.
 R=B*D**3-(qr*sr[:,None,:])@vr
 r=(np.abs(R)+D**2-1)//D**2
 assert int(r.max())**2*n**3 < 2**63
 residual=ceilingsqrt(n*np.sum(r*r,axis=(1,2)))
 # upper triangle rank-one nuclear sum, use norms outward.
 u2=np.sum(qr*qr,axis=1);v2=np.sum(vr*vr,axis=2)
 un=ceilingsqrt(u2);vn=ceilingsqrt(v2)
 assert int(sr.max())*int(un.max())*int(vn.max())*n<2**63
 assert int(sr.max())*int(un.max())*int(vn.max())*n+int(residual.max())*D**2+D**2<2**63
 numerator=np.sum(sr*un*vn,axis=1)+residual*D**2
 upper=(numerator+D**2-1)//D**2 # units 1/D
 # Dual contraction estimate and lower min singular value on demand.
 Gu=qr.transpose(0,2,1)@qr-D**2*np.eye(n,dtype=np.int64)
 Gv=vr@vr.transpose(0,2,1)-D**2*np.eye(n,dtype=np.int64)
 du=np.max(np.sum(np.abs(Gu),axis=2),axis=1);dv=np.max(np.sum(np.abs(Gv),axis=2),axis=1)
 assert np.all(du+dv<D**2)
 # ||U V^T||<=1+(du+dv)/D²; dual value numerator Tr B^T U V.
 dual=np.sum(B*(qr@vr),axis=(1,2))
 # exact rational LB nuclear norm = dual/(D²+du+dv)
 return upper,dual,du,dv,sr[:,-1],residual
from collections import Counter,defaultdict
def classes(L,M,kind):
 n,bonds,tree,extra,pla,sgn=geometry(L,M,kind)
 E0=np.zeros((n,n),dtype=np.int64)
 for i,j,c in bonds:E0[i,j]=1
 # Reconstruct oriented winding loops on A paths in primitive unit coordinates.
 if kind=='hex':
  key=lambda x,y:((4*x+2*y)%12,(-2*x+2*y)%12)
  steps=[[(1,0)]*2+[(0,1)]*2,[(-1,0)]*2+[(0,1)]*4]
 else:
  key=lambda x,y:(x%L,y%M);steps=[[(1,0)]*L,[(0,1)]*M]
 reps={key(x,y):(x,y)for x,y in product(range(n),repeat=2)}
 X=sorted(reps);ix={s:i for i,s in enumerate(X)}
 loops=[]
 for step in steps:
  x=y=0;E=[]
  for dx,dy in step:
   a=ix[key(x,y)];b=ix[key(x+dx,y+dy)]
   # elementary A step via B at lower coordinate along that axis.
   j=ix[key(x+min(0,dx),y+min(0,dy))]
   E.extend([(a,j),(b,j)]);x+=dx;y+=dy
  assert key(x,y)==key(0,0)and all(E0[i,j]for i,j in E)
  loops.append(E)
 # GF2 independence face+winding signs.
 extidx={(i,j):k for k,(i,j,c)in enumerate(extra)}
 def char(E):
  w=0
  for i,j in E:
   if(i,j)in extidx:w^=1<<extidx[i,j]
  return w
 basis={}
 for E in pla+loops:
  w=char(E)
  while w and w.bit_length()-1 in basis:w^=basis[w.bit_length()-1]
  if w:basis[w.bit_length()-1]=w
 assert len(basis)==len(extra)==n+1
 groups={};cnt=Counter();minD=None
 for start in range(0,1<<len(extra),256):
  masks=np.arange(start,min(start+256,1<<len(extra)),dtype=np.int64)
  B=np.repeat(E0[None,:,:],len(masks),axis=0)
  for k,(i,j,c)in enumerate(extra):B[:,i,j]=1-2*((masks>>k)&1)
  U,s,V=np.linalg.svd(B.astype(float));u=np.rint(U*D).astype(np.int64);q=np.maximum(0,np.rint(s*D)).astype(np.int64);v=np.rint(V*D).astype(np.int64)
  assert np.max(np.abs(u))<=D and np.max(np.abs(v))<=D and np.max(q)<=3*D and n*3*D**3+D**3<2**63
  R=B*D**3-(u*q[:,None,:])@v
  r=(np.abs(R)+D**2-1)//D**2
  assert int(r.max())**2*n**3<2**62
  err=ceilingsqrt(n*np.sum(r*r,axis=(1,2)))
  Gu=u.transpose(0,2,1)@u-D**2*np.eye(n,dtype=np.int64)
  Gv=v@v.transpose(0,2,1)-D**2*np.eye(n,dtype=np.int64)
  du=np.max(np.sum(np.abs(Gu),axis=2),axis=1);dv=np.max(np.sum(np.abs(Gv),axis=2),axis=1)
  assert np.all(du+dv<D**2)
  flux=np.array([np.prod(B[:,tuple(i for i,j in E),tuple(j for i,j in E)],axis=1)for E in pla]).T
  nv=np.sum(flux<0,axis=1)
  wilson=np.array([np.prod(B[:,tuple(i for i,j in E),tuple(j for i,j in E)],axis=1)for E in loops]).T
  for k in range(len(masks)):
   det=det_bareiss(B[k]);target=sgn*int(np.prod([B[k,i,j]for i,j,c in bonds]));eta=1 if not det else target*((det>0)-(det<0))*(-1)**n
   assert eta in(-1,1)
   a,b=F(int(du[k]),D**2),F(int(dv[k]),D**2)
   eps=F(int(err[k]),D)+(a+b+a*b)*F(int(sum(q[k])),D)
   z=tuple(int(x)for x in q[k]);key2=(int(nv[k]),tuple(map(int,wilson[k])),eta,z)
   if key2 not in groups:groups[key2]=[0,eps]
   groups[key2][0]+=1;groups[key2][1]=max(groups[key2][1],eps)
   cnt[int(nv[k]),tuple(map(int,wilson[k])),eta]+=1
 assert sum(x[0]for x in groups.values())==1<<len(extra)
 assert sum(v for k,v in cnt.items()if k[0]==0)==4
 print(kind,L,M,'gauge classes',1<<len(extra),'groups',len(groups),'max epsilon',float(max(x[1]for x in groups.values())),'no vortex states:',[(k,v)for k,v in cnt.items()if k[0]==0],flush=True)
 return n,groups
from decimal import Decimal as Dec,Context,ROUND_FLOOR,ROUND_CEILING,InvalidOperation,DivisionByZero,Overflow,Underflow,Subnormal
from functools import lru_cache
import json
Clo=Context(prec=45,rounding=ROUND_FLOOR,Emin=-999999,Emax=999999)
Chi=Context(prec=45,rounding=ROUND_CEILING,Emin=-999999,Emax=999999)
for C in (Clo,Chi):
 for t in (InvalidOperation,DivisionByZero,Overflow,Underflow,Subnormal):C.traps[t]=True
Z=Dec(0);O=Dec(1)
def dyad(x,C):
 x=F(x);return C.divide(Dec(x.numerator),Dec(x.denominator))
def add(x,y):return Clo.add(x[0],y[0]),Chi.add(x[1],y[1])
def mul(x,y):
 assert x[0]>=0 and y[0]>=0
 return Clo.multiply(x[0],y[0]),Chi.multiply(x[1],y[1])
@lru_cache(maxsize=None)
def expi(x):
 # exact rational scaling and positive Taylor, no Decimal elementary transcendental.
 x=F(x);neg=x<0;x=abs(x);r=0
 while x>F(1,8):x/=2;r+=1
 ylo=dyad(x,Clo);yhi=dyad(x,Chi)
 def series(y,C,upper):
  a=s=O
  for k in range(1,33):
   a=C.divide(C.multiply(a,y),Dec(k));s=C.add(s,a)
  if upper:s=C.add(s,C.multiply(Dec(2),C.divide(C.multiply(a,y),Dec(33))))
  for _ in range(r):s=C.multiply(s,s)
  return s
 a,b=series(ylo,Clo,False),series(yhi,Chi,True)
 return (Clo.divide(O,b),Chi.divide(O,a))if neg else(a,b)
def ln_small(x):
 # exact x in [1,2], z∈[0,1/3], ln=2*atanh z. Tail < 2 * first missing term; use 3×last/next on upper.
 assert F(1)<=x<=F(2);z=(x-1)/(x+1)
 def series(C,up):
  y=dyad(z,C);w=C.multiply(y,y);a=y;s=Z
  for m in range(80):
   s=C.add(s,C.divide(a,Dec(2*m+1)));a=C.multiply(a,w)
  if up:s=C.add(s,C.multiply(Dec(2),C.divide(a,Dec(161))))
  return C.multiply(Dec(2),s)
 return series(Clo,False),series(Chi,True)
L2=ln_small(F(2))
def lni(x):
 x=F(x);assert x>0;k=0
 while x>=2:x/=2;k+=1
 while x<1:x*=2;k-=1
 a,b=ln_small(x)
 if k>=0:return Clo.add(a,Clo.multiply(Dec(k),L2[0])),Chi.add(b,Chi.multiply(Dec(k),L2[1]))
 return Clo.add(a,Clo.multiply(Dec(k),L2[1])),Chi.add(b,Chi.multiply(Dec(k),L2[0]))
def parity(q,beta,eta):
 e=(O,O);o=(Z,Z)
 for a in q:
  w=expi(-2*beta*F(a,D))
  e,o=add(e,mul(o,w)),add(o,mul(e,w))
 return e if eta==1 else o
def prob(A,B):
 assert A[0]>0 and B[0]>0
 return (Clo.divide(A[0],Chi.add(A[0],B[1])),Chi.divide(A[1],Clo.add(A[1],B[0])))
def fmt(p):
 return [str(p[0]),str(p[1])]
def sumcat(d,pred):
 s=(Z,Z)
 for k,v in d.items():
  if pred(k):s=add(s,v)
 return s
def run(L,M,kind):
 n,G=classes(L,M,kind);dim=(1<<(2*n));Dv=((1<<(n+1))-4)*(1<<(n-1));assert sum(v[0]for v in G.values())*(1<<(n-1))==dim
 # Infinite-T calibration: each parity has exactly 2^(n-1) states, each independent Wilson sign maps 2^(n-1) gauge classes.
 counts=Counter()
 for (nv,W,eta,q),(c,eps)in G.items():counts[W]+=c
 assert set(counts.values())=={1<<(n-1)}
 assert sum(c for(nv,W,eta,q),(c,eps)in G.items()if nv==0)==4
 q0=next(iter(G))[3]
 assert parity(q0,F(0),1)==parity(q0,F(0),-1)==(Dec(1<<(n-1)),Dec(1<<(n-1)))
 out=[]
 for T in map(F,('0.005','0.01','0.02','0.03','0.05','0.075','0.1','0.2','0.5','1')):
  beta=1/(4*T);cats={};unit={};expect=(Z,Z)
  for (nv,W,eta,q),(cnt,eps) in G.items():
   # branch all physical parity excitation energies within eps per eigenstate from Mirsky nuclear distance.
   e=parity(q,beta,eta)
   shift=F(sum(q),D)-20
   a=expi(beta*(shift-eps))[0];b=expi(beta*(shift+eps))[1]
   weight=mul(mul(e,(a,b)),(Dec(cnt),Dec(cnt)))
   k=(nv,W);cats[k]=add(cats.get(k,(Z,Z)),weight)
   expect=add(expect,mul(weight,(Dec(nv),Dec(nv))))
  total=sumcat(cats,lambda k:True);v=sumcat(cats,lambda k:k[0]>0);z=sumcat(cats,lambda k:k[0]==0)
  P=prob(v,z)
  W={str(w):fmt(prob(sumcat(cats,lambda k:k[1]==w),sumcat(cats,lambda k:k[1]!=w)))for w in sorted(counts)}
  # conditional vortex-free Wilson sector weights, separate total.
  W0={str(w):fmt(prob(sumcat(cats,lambda k:k[0]==0 and k[1]==w),sumcat(cats,lambda k:k[0]==0 and k[1]!=w)))for w in sorted(counts)}
  lo=lni(total[0])[0];hi=lni(total[1])[1]
  # raw F = -20 -4T log Zshift ; use exact F product then directed conversion.
  Flo=dyad(F(-20)-4*T*F(hi),Clo);Fhi=dyad(F(-20)-4*T*F(lo),Chi)
  # expected local vortex count per plaquette. Exact positive denominator quotient.
  ev=(Clo.divide(expect[0],Chi.multiply(Dec(n),total[1])),Chi.divide(expect[1],Clo.multiply(Dec(n),total[0])))
  gap=F('0.2694815')if kind=='rect'else F('0.1335598')
  bb=expi(-beta*gap)[1];q=Chi.multiply(Dec(Dv),bb);base=Chi.divide(q,Clo.add(O,q))
  assert P[0]<=P[1] and Flo<=Fhi and P[1]<=1
  out.append(dict(T_spin=str(T),raw_F=fmt((Flo,Fhi)),vortex_probability=fmt(P),vortex_fraction_mean=fmt(ev),wilson_weights=W,conditional_no_vortex_wilson=W0,gap_only_upper=str(base)))
  print(kind,L,M,"T",str(T),"Pv",float(P[0]),float(P[1]),"raw F",float(Flo),float(Fhi),"gap-only",float(base),flush=True)
 return dict(lattice=[L,M,kind],N=2*n,groups=len(G),physical_dim=dim,data=out)
def parity_mom(q,beta,eta):
 e=(O,O);o=(Z,Z);me=(Z,Z);mo=(Z,Z)
 for a in q:
  cost=F(2*a,D);w=expi(-beta*cost);c=(dyad(cost,Clo),dyad(cost,Chi))
  en=add(e,mul(o,w));on=add(o,mul(e,w))
  men=add(me,mul(add(mo,mul(o,c)),w))
  mon=add(mo,mul(add(me,mul(e,c)),w))
  e,o,me,mo=en,on,men,mon
 return (e,me)if eta==1 else(o,mo)
def evaluate(G,T,needmom=True):
 beta=1/(4*T);cats=[(Z,Z),(Z,Z)];mom=[(Z,Z),(Z,Z)]
 for (nv,W,eta,q),(count,eps)in G.items():
  # nominal excitation recursion + shifted energy score.
  E,M=parity_mom(q,beta,eta)
  C=20-F(sum(q),D);assert C>eps
  # all E+20 >0 for true sector, shift exactly.
  I=add(M,mul(E,(dyad(C-eps,Clo),dyad(C+eps,Chi))))
  shift=-C
  scale=(expi(beta*(shift-eps))[0],expi(beta*(shift+eps))[1])
  scale=mul(scale,(Dec(count),Dec(count)))
  k=int(nv>0);cats[k]=add(cats[k],mul(E,scale));mom[k]=add(mom[k],mul(I,scale))
 P=prob(cats[1],cats[0])
 mean=[(Clo.divide(m[0],c[1]),Chi.divide(m[1],c[0]))for m,c in zip(mom,cats)]
 return P,mean
for L,M,kind in [(3,4,'rect'),(2,2,'hex')]:
 n,G=classes(L,M,kind)
 l,h=F(1,100),F(1,50)
 a,El=evaluate(G,l);b,Eh=evaluate(G,h)
 # Both conditional energies increase with T (variance/T²), compare vortex cold lower and zero hot upper.
 d=Clo.subtract(El[1][0],Eh[0][1])
 assert d>0 and a[1]<Dec('0.5') and b[0]>Dec('0.5')
 print(kind,'minimum raw conditional energy difference on [.01,.02]',str(d),'Ev low T shifted',fmt(El[1]),'E0 high shifted',fmt(Eh[0]),flush=True)
 # certified bisection using nonoverlap intervals; if a midpoint overlaps 1/2, refine nearby quartiles.
 for _ in range(13):
  mid=(l+h)/2;p,em=evaluate(G,mid)
  if p[1]<Dec('.5'):l=mid
  elif p[0]>Dec('.5'):h=mid
  else:
   left=(l+mid)/2;right=(h+mid)/2;pl,_=evaluate(G,left);pr,_=evaluate(G,right)
   changed=False
   if pl[1]<Dec('.5'):l=left;changed=True
   if pr[0]>Dec('.5'):h=right;changed=True
   if not changed:break
 pl,_=evaluate(G,l);pr,_=evaluate(G,h)
 assert pl[1]<Dec('.5')<pr[0]
 print(kind,'unique finite crossover T interval',str(l),str(h),float(l),float(h),'P endpoints',fmt(pl),fmt(pr),flush=True)
