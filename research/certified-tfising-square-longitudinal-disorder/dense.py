import numpy as np,json,math
from fractions import Fraction as F
n=9;sites=[(i,j) for i in range(-1,2) for j in range(-1,2)]
edges=[(i,j) for i in range(n) for j in range(i) if sum(abs(sites[i][k]-sites[j][k]) for k in range(2))==1]
d=[4-sum(i in e for e in edges) for i in range(n)]
bs=[[b for b in range(1<<n) if b.bit_count()%2==p] for p in [0,1]]
idx=[{b:i for i,b in enumerate(B)} for B in bs];N=1<<(n-1)
def H(h,p):
 B=bs[p];D=h.denominator;A=np.diag([-h.numerator*(n-2*b.bit_count()) for b in B]).astype(np.int64)
 for i,b in enumerate(B):
  for a,c in edges:A[i,idx[p][b^(1<<a)^(1<<c)]]=-D
 return A
def up_sqrt(f,S=10**15):
 assert f>=0;u=(f.numerator*S*S+f.denominator-1)//f.denominator
 k=math.isqrt(u);k+=k*k<u
 assert F(k*k,S*S)>=f
 return F(k,S)
def dot(x,y):return sum(int(a)*int(b) for a,b in zip(x,y))
def cert(h):
 D=h.denominator;A=H(h,0);B=H(h,1);ev,V=np.linalg.eigh(A/D);p=np.rint(np.abs(V[:,0])*10**10).astype(np.int64);assert min(p)>0
 # all matvec bounded by absolute row sum * max vector
 assert int(np.max(np.sum(np.abs(A),axis=1)))*int(max(p))<2**63
 Ap=A@p;Q=dot(p,p);Er=F(dot(p,Ap),D*Q)
 r2=sum((F(int(x),D)-Er*int(y))**2 for x,y in zip(Ap,p))/Q
 # rank one interlacing: A+30 D e0e0 >= mu D I proves second eigen >= mu
 mu=F(Er.numerator//Er.denominator+4);assert mu>Er
 C=A.copy();C[0,0]+=30*D;C-=int(mu*D)*np.eye(N,dtype=np.int64)
 S=10**6;R=np.rint(np.linalg.cholesky(C-np.eye(N,dtype=np.int64))*S).astype(np.int64)
 assert N*int(np.max(np.abs(R)))**2+int(np.max(np.abs(C)))*S*S < 2**63
 res=C*S*S-R@R.T;diag=np.diag(res);marg=diag-(np.sum(np.abs(res),axis=1)-np.abs(diag))
 assert min(marg)>0
 # verified rank second bound, Temple and residual eigenvector
 El=Er-r2/(mu-Er);eps=2*up_sqrt(r2)/(mu-Er)
 # odd Collatz
 v=np.linalg.eigh(B/D)[1][:,0];o=np.rint(np.abs(v)*10**10).astype(np.int64);assert min(o)>0
 assert int(np.max(np.sum(np.abs(B),axis=1)))*int(max(o))<2**63
 odd=min(F(int(x),D*int(y)) for x,y in zip(B@o,o));gap=odd-Er;assert gap>0
 # Z0, W flip one X bit; numerator in common X-occupation coordinates
 Zp=np.array([p[idx[0][b^(1<<4)]] for b in bs[1]],dtype=np.int64)
 Wp=np.array([sum(d[i]*int(p[idx[0][b^(1<<i)]]) for i in range(n)) for b in bs[1]],dtype=np.int64)
 y=np.rint(np.linalg.solve(B/D-float(Er)*np.eye(N),Zp)).astype(np.int64)
 assert int(np.max(np.sum(np.abs(B),axis=1)))*int(np.max(np.abs(y)))<2**63
 ry2=sum((F(int(b),D)-Er*int(v)-int(u))**2 for b,v,u in zip(B@y,y,Zp))/Q
 val=2*F(dot(Wp,y),Q)
 # each of two ground wavefunction positions contributes eps; resolvent shift bound; solve residual
 err=2*sum(d)*(2*eps/gap+(Er-El)/(gap*gap)+up_sqrt(ry2)/gap)
 lo=val-err;hi=val+err
 assert hi<1
 chi=[]
 for i in range(n):
  Zi=np.array([p[idx[0][b^(1<<i)]] for b in bs[1]],dtype=np.int64)
  zval=2*F(dot(Zi,y),Q);zerr=err/sum(d);chi.append([str(zval-zerr),str(zval+zerr)])
 return dict(chi=chi,h=str(h),Elo=str(El),Ehi=str(Er),even_second=str(mu),odd_lower=str(odd),gap=str(gap),psd_min=int(min(marg)),residual2=str(r2),v_error=str(eps),solve_residual2=str(ry2),value=str(val),error=str(err),lower=str(lo),upper=str(hi),float=[float(lo),float(hi),float(err)],p=list(map(int,p)),odd_v=list(map(int,o)),y=list(map(int,y)))
for h in [F(69,20),F(7,2),F(4)]:
 print(json.dumps(cert(h)),flush=True)
