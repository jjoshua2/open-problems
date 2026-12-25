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
 return hi
if __name__=='__main__':
 for n,h in [(21,F(83,25)),(25,F(329,100))]:
  S=[(i,j) for i in range(-2,3) for j in range(-2,3) if n==25 or abs(i)+abs(j)<4]
  t=time.perf_counter();M=model(S);assert certify(M,h)<1
  print('seconds',time.perf_counter()-t,flush=True)
