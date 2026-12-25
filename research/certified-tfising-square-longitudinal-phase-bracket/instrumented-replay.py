import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,itertools,math,json
from fractions import Fraction as F
from collections import Counter
def groupdata(side,clip=False):
 S=sorted([(x,y)for x,y in itertools.product(range(-(side//2),side//2+1),repeat=2) if not(clip and abs(x)==abs(y)==side//2)],reverse=True)
 raw=[x for x in S if x!=(0,0)];idx={p:i for i,p in enumerate(raw)}
 P=[tuple(idx[(sx*(y if sw else x),sy*(x if sw else y))]for x,y in raw)for sw,sx,sy in itertools.product((0,1),(-1,1),(-1,1))]
 assert len(set(P))==8
 E=[]
 for x,y in S:
  for v in [(x+1,y),(x,y+1)]:
   if v in S:E.append(((x,y),v))
 masks=[sum(1<<idx[p]for p in e if p!=(0,0))for e in E]
 d={p:4-sum(p in e for e in E)for p in S};assert sum(d.values())==4*len(S)-2*len(E)
 return S,raw,idx,P,E,masks,d
def orbitmap(P):
 n=len(P[0]);R=1<<n;raw=np.arange(R,dtype=np.uint32);canon=raw.copy()
 for p in P:
  # LUT permutes raw bytes as a unit, alternative to per-word bit permutation.
  tables=[]
  for k in range((n+7)//8):
   t=np.zeros(256,dtype=np.uint32)
   for j in range(256):
    t[j]=sum(((j>>i)&1)<<p[8*k+i]for i in range(min(8,n-8*k)))
   tables.append(t)
  z=np.zeros_like(raw)
  for k,t in enumerate(tables):z|=t[(raw>>(8*k))&255]
  np.minimum(canon,z,out=canon)
 reps=raw[canon==raw];rank=np.full(R,-1,dtype=np.int32);rank[reps]=np.arange(len(reps),dtype=np.int32)
 ids=rank[canon];assert ids.min()==0 and ids.max()==len(reps)-1
 mult=np.bincount(ids,minlength=len(reps)).astype(np.int64);assert set(mult)<={1,2,4,8} and mult.sum()==R
 return reps,ids,mult
class Quot:
 def __init__(self,side,clip=False):
  S,raw,idx,P,E,masks,d=groupdata(side,clip);r,ids,m=orbitmap(P)
  self.S,self.raw,self.idx,self.E,self.masks,self.d=S,raw,idx,E,masks,d
  self.r,self.ids,self.m=r,ids,m
  byte=np.array([x.bit_count()for x in range(256)],np.int64)
  self.pop=sum(byte[(r>>(8*k))&255]for k in range((len(raw)+7)//8))
  self.tr=[ids[r^np.uint32(v)]for v in masks]
  self.ztr={p:ids[r^np.uint32(0 if p==(0,0)else 1<<idx[p])]for p in S}
 def dfield(self,h,parity):
  pop=self.pop+((self.pop+parity)%2)
  return -h.numerator*(len(self.S)-2*pop)
 def mv(self,h,parity,p):
  diag=self.dfield(h,parity);D=h.denominator
  assert (int(abs(diag).max())+D*len(self.E))*int(abs(p).max())<2**63
  q=diag*p
  for t in self.tr:q-=D*p[t]
  return q
 def W(self,p):
  assert sum(self.d.values())*int(abs(p).max())<2**63
  return sum((self.d[v]*p[self.ztr[v]]for v in self.S if self.d[v]),np.zeros_like(p))
 def dot(self,a,b):return sum(int(m)*int(x)*int(y)for m,x,y in zip(self.m,a,b))
 def check_balance(self):
  # Exact dense count reciprocity for small shapes (all entries).
  R=len(self.r);N=np.zeros((R,R),np.int64)
  for t in self.tr:np.add.at(N,(np.arange(R),t),1)
  assert np.array_equal(self.m[:,None]*N,N.T*self.m[None,:])
 def small_prop(self,h,parity,minor=False):
  n=len(self.r);diag=self.dfield(h,parity);A=np.diag(diag.astype(float))
  for t in self.tr:np.add.at(A,(np.arange(n),t),-h.denominator)
  root=np.sqrt(self.m);B=A*root[:,None]/root[None,:]/h.denominator
  assert np.max(abs(B-B.T))<1e-10
  if minor:B=B[1:,1:];root=root[1:]
  v=np.linalg.eigh((B+B.T)/2)[1][:,0]/root
  p=np.rint(abs(v)*10**13).astype(np.int64);assert p.min()>0
  return p
 def verify(self,h,p,minor,odd,y):
  # Quotient arrays raw orbit amplitude, even/odd share same reps; vacuum r=0.
  n=len(self.r);D=h.denominator;assert self.r[0]==0 and p.shape==(n,)and odd.shape==(n,)and minor.shape==(n-1,)and y.shape==(n,)
  assert min(p)>0 and min(odd)>0 and min(minor)>0
  norm=self.dot(p,p);A=self.mv(h,0,p);ER=F(self.dot(p,A),D*norm)
  def r2(A,x,E,src=None):
   a,b=E.numerator,E.denominator
   if src is None:src=np.zeros_like(x)
   return F(sum(int(m)*(int(q)*b-int(v)*a*D-int(z)*D*b)**2 for m,q,v,z in zip(self.m,A,x,src)),D*D*b*b*norm)
  z=np.concatenate([[0],minor]).astype(np.int64);mu=min(F(int(x),D*int(v))for x,v in zip(self.mv(h,0,z)[1:],minor));assert mu>ER
  rr=r2(A,p,ER);EL=ER-rr/(mu-ER)
  def up(x):
   Q=10**16;z=math.isqrt(x.numerator*Q*Q//x.denominator);return F(z+(F(z*z,Q*Q)<x),Q)
  ev=2*up(rr)/(mu-ER)
  od=min(F(int(x),D*int(v))for x,v in zip(self.mv(h,1,odd),odd));gap=od-ER;assert gap>0
  # center Z maps equal raw representative.
  ry=up(r2(self.mv(h,1,y),y,ER,p))
  val=2*F(self.dot(self.W(p),y),norm);err=2*sum(self.d.values())*(2*ev/gap+(ER-EL)/(gap*gap)+ry/gap)
  return dict(n=len(self.S),h=str(h),orbits=n,Er=str(ER),El=str(EL),mu=str(mu),odd=str(od),gap=str(gap),r2=str(rr),ry2=str(r2(self.mv(h,1,y),y,ER,p)),eps=str(ev),residual=str(ry),value=str(val),q=[str(val-err),str(val+err)],float=[float(val-err),float(val+err)])

import numpy as np,time,json,math
from scipy.sparse.linalg import LinearOperator,eigsh,cg
from fractions import Fraction as F
def model(S):
 S=sorted(s for s in S if s!=(0,0))+[(0,0)] # omit invariant center bit
 n=len(S);N=1<<(n-1);B=np.arange(N,dtype=np.int32)
 perms=[]
 for sw in [False,True]:
  for sx in [-1,1]:
   for sy in [-1,1]:
    p=[S.index((sx*(y if sw else x),sy*(x if sw else y))) for x,y in S]
    assert p[-1]==n-1 and len(set(p))==n
    perms.append(p)
 assert len(set(map(tuple,perms)))==8
 canon=B.copy()
 for p in perms:
  t=np.zeros(N,dtype=np.int32)
  for c in range(0,n-1,8):
   lut=np.array([sum((1<<p[c+i]) for i in range(min(8,n-1-c)) if b>>i&1) for b in range(256)],dtype=np.int32)
   t|=lut[(B>>c)&255]
  np.minimum(canon,t,out=canon)
 rep=B[canon==B];del t
 ids=np.empty(N,dtype=np.int32);ids[rep]=np.arange(len(rep),dtype=np.int32);idx=ids[canon];del ids,canon,B
 sizes=np.bincount(idx,minlength=len(rep)).astype(np.int64);assert sum(sizes)==N and np.all((sizes==1)|(sizes==2)|(sizes==4)|(sizes==8))
 sqrt=np.sqrt(sizes);count=np.zeros(len(rep),dtype=np.int8)
 for i in range(n-1):count+=(rep>>i&1).astype(np.int8)
 E=[(i,j) for i in range(n) for j in range(i) if abs(S[i][0]-S[j][0])+abs(S[i][1]-S[j][1])==1]
 d=np.array([4-sum(i in e for e in E) for i in range(n)],dtype=np.int64)
 flips=np.array([idx[rep^(((1<<i)^(1<<j))&(N-1))] for i,j in E],dtype=np.int32)
 Z=np.array([idx[rep^((1<<i)&(N-1))] for i,w in enumerate(d) if w],dtype=np.int32)
 ext=d[d>0];del idx
 return n,rep,sizes,sqrt,count,flips,Z,ext
def up_sqrt(f,S=10**18):
 assert f>=0;u=(f.numerator*S*S+f.denominator-1)//f.denominator
 k=math.isqrt(u);k+=k*k<u
 assert F(k*k,S*S)>=f
 return F(k,S)
def certify(M,h,scale=10**14):
 n,rep,sizes,sqrt,count,flips,Z,ext=M;N=len(rep);D=h.denominator
 diag=[-h.numerator*(n-2*(count+((count+p)&1)).astype(np.int64)) for p in [0,1]]
 row_bound=max(int(np.max(np.abs(a))) for a in diag)+D*len(flips)
 def imv(x,p):
  assert row_bound*int(np.max(np.abs(x)))<2**63
  y=diag[p]*x
  for f in flips:y-=D*x[f]
  return y
 def mv(x,p):
  a=x/sqrt;y=diag[p].astype(float)/D*a
  for f in flips:y-=a[f]
  return sqrt*y
 def tailmv(x):
  a=np.r_[0,x]
  return mv(a,0)[1:]
 A=[LinearOperator((N,N),matvec=lambda x,p=p:mv(x,p),dtype=np.float64) for p in [0,1]]
 tail=LinearOperator((N-1,N-1),matvec=tailmv,dtype=np.float64)
 def prop(A,s,warm=None):
  if warm is None: warm=np.ones(A.shape[0],dtype=float)
  ev,V=eigsh(A,k=1,which='SA',tol=2e-13,v0=warm,ncv=12)
  x=np.rint(np.abs(V[:,0]/s)*scale).astype(np.int64)
  assert min(x)>0
  return x
 # exact weighted dot in orbit amplitudes (expanded full configurations)
 def dot(a,b,sz=sizes):return sum(int(m)*int(x)*int(y) for m,x,y in zip(sz,a,b))
 p=prop(A[0],sqrt)
 Q=dot(p,p);Ap=imv(p,0);Er=F(dot(p,Ap),D*Q)
 E_num=Er.numerator;E_den=Er.denominator
 r2=F(sum(int(m)*(int(x)*E_den-int(y)*E_num*D)**2 for m,x,y in zip(sizes,Ap,p)),D*D*E_den*E_den*Q)
 o=prop(tail,sqrt[1:],sqrt[1:]);Ao=imv(np.r_[0,o],0)[1:]
 mu=min(F(int(x),D*int(y)) for x,y in zip(Ao,o));assert mu>Er
 El=Er-r2/(mu-Er);eps=2*up_sqrt(r2)/(mu-Er)
 vo=prop(A[1],sqrt);odd=min(F(int(x),D*int(y)) for x,y in zip(imv(vo,1),vo));gap=odd-Er;assert gap>0
 # Z_center flips omitted bit only, maps even to odd same representative
 Wp=sum((w*p[f] for f,w in zip(Z,ext)),np.zeros(N,dtype=np.int64))
 assert int(sum(ext))*int(max(p))<2**63
 y,info=cg(LinearOperator((N,N),matvec=lambda x:mv(x,1)-float(Er)*x,dtype=np.float64),p*sqrt,rtol=3e-14,maxiter=1000);assert info==0
 y=np.rint(y/sqrt).astype(np.int64);Cy=imv(y,1)
 ry2=F(sum(int(m)*(int(b)*E_den-int(v)*E_num*D-int(u)*D*E_den)**2 for m,b,v,u in zip(sizes,Cy,y,p)),D*D*E_den*E_den*Q)
 val=2*F(dot(Wp,y),Q)
 err=2*sum(map(int,ext))*(2*eps/gap+(Er-El)/(gap*gap)+up_sqrt(ry2)/gap)
 lo=val-err;hi=val+err
 print(json.dumps(dict(n=n,norbits=N,h=str(h),orbits_by_size={str(i):int(np.count_nonzero(sizes==i)) for i in [1,2,4,8]},Elo=str(El),Ehi=str(Er),mu=str(mu),odd_lower=str(odd),gap=str(gap),r2=str(r2),eps=str(eps),ry2=str(ry2),val=str(val),err=str(err),lo=str(lo),hi=str(hi),minimum_proposal=[int(min(p)),int(min(o)),int(min(vo))],float=[float(lo),float(hi),float(err)])),flush=True)

 # Independent alternate reverse coordinate orbit map and directly weighted integer residual.
 G=Quot(5,clip=(n==21))
 assert len(G.r)==N and G.m.sum()==sizes.sum()
 raw_rev=np.zeros_like(rep,dtype=np.uint32)
 for i in range(n-1):raw_rev|=((rep.astype(np.uint32)>>i)&1)<<(n-2-i)
 perm=G.ids[raw_rev]
 assert np.unique(perm).size==N and perm[0]==0 and np.array_equal(G.m[perm],sizes)
 def mapraw(x):
  z=np.empty_like(x);z[perm]=x;return z
 P=mapraw(p);O=mapraw(np.r_[0,o])[1:];V=mapraw(vo);Y=mapraw(y)
 alt=G.verify(h,P,O,V,Y)
 assert F(alt['Er'])==Er and F(alt['mu'])==mu and F(alt['odd'])==odd and F(alt['r2'])==r2 and F(alt['ry2'])==ry2 and F(alt['value'])==val
 al,ah=map(F,alt['q'])
 assert al<=hi and lo<=ah and ah<1
 print("ALT",json.dumps(alt),flush=True)
 return hi
if __name__=='__main__':
 for n,h in [(21,F(83,25)),(25,F(329,100))]:
  S=[(i,j) for i in range(-2,3) for j in range(-2,3) if n==25 or abs(i)+abs(j)<4]
  t=time.perf_counter();M=model(S);assert certify(M,h)<1
  print('seconds',time.perf_counter()-t,flush=True)
