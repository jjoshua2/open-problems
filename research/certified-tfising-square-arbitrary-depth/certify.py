import numpy as np,itertools,json
from fractions import Fraction as F
from math import gcd
# graph types connected square induced up to 4 vertices
graphs=[(1,[]),(2,[(0,1)]),(3,[(0,1),(1,2)]),(4,[(0,1),(1,2),(2,3)]),(4,[(0,1),(0,2),(0,3)]),(4,[(0,1),(1,2),(2,3),(3,0)])]
def floor(h,m=12):
 out=[]
 for n,E in graphs:
  N=1<<n;b=np.arange(N);z=1-2*((b[:,None]>>np.arange(n))&1);d=np.array([4-sum(i in e for e in E) for i in range(n)],dtype=np.int64)
  D=h.denominator*m; hh=int(h*D); assert D% m==0
  Z=-sum((z[:,i]*z[:,j] for i,j in E),np.zeros(N,dtype=np.int64))*D
  flips=np.array([b^(1<<i) for i in range(n)])
  A=np.zeros((N,N),dtype=np.float64)
  for i in range(n): A[b,flips[i]]=-float(h)
  # exact denominator for min grid lambda+penalty
  Q=2*D*m*m; best=None;minq=None;minv=10**12
  it=itertools.product(range(m+1),repeat=n)
  while (batch:=list(itertools.islice(it,512))):
   x=np.array(batch,dtype=np.int64); diag=Z[None,:]-(x*d)@z.T*(D//m)
   H=np.broadcast_to(A,(len(x),N,N)).copy();H[:,b,b]=diag/D
   _,V=np.linalg.eigh(H); v=np.rint(np.abs(V[:,:,0])*10**10).astype(np.int64); assert np.min(v)>0
   Av=diag*v-hh*sum(v[:,f] for f in flips)
   assert np.max(np.abs(diag))*10**10+hh*n*10**10<2**63
   # exact floor, no numeric trust
   lam=np.min(Av//v,axis=1)
   q=lam*(2*m*m)+D*((x*x)@d)
   assert np.max(np.abs(lam))*(2*m*m)+D*m*m*sum(d)<2**63
   j=int(np.argmin(q)); val=int(q[j]); minv=min(minv,int(v.min()))
   if best is None or val<best:best=val;minq=x[j].tolist()
  grid=F(best,Q*n); reserve=F(int(sum(d)),8*m*m*n)
  result=grid-reserve;out.append((n,E,str(grid),str(reserve),str(result),minq,minv))
 return out
def trial(h,w=2,l=4,a=F(56,100)):
 n=w*l;N=1<<n;b=np.arange(N);z=1-2*((b[:,None]>>np.arange(n))&1)
 E=[(i,i+1) for i in range(n) if i%w<w-1]+[(i,i+w) for i in range(n-w)]
 d=np.array([4-sum(i in e for e in E) for i in range(n)],dtype=np.int64)
 A=np.diag((-sum(z[:,i]*z[:,j] for i,j in E)-float(a)*(z@d)).astype(float))
 for i in range(n): A[b,b^(1<<i)]=-float(h)
 _,V=np.linalg.eigh(A);v=np.rint(np.abs(V[:,0])*10**6).astype(np.int64);assert min(v)>0
 # arithmetic convert to Python integers
 p=list(map(int,v)); q=sum(x*x for x in p); Z=[sum(p[j]**2*int(z[j,i]) for j in range(N)) for i in range(n)]
 internal=-sum(sum(p[k]**2*int(z[k,i])*int(z[k,j]) for k in range(N)) for i,j in E)
 X=sum(p[k]*p[k^(1<<i)] for k in range(N) for i in range(n))
 seam=[(i,i-w+1) for i in range(w-1,n,w)]+[(i,i-(l-1)*w) for i in range((l-1)*w,n)]
 Es=-sum(Z[i]*Z[j] for i,j in seam)
 U=(F(internal,q)-h*F(X,q)+F(Es,q*q))/n
 return dict(w=w,l=l,a=str(a),q=q,internal=internal,X=X,Z=Z,seam=seam,Es=Es,U=str(U),vector=p)
if __name__=='__main__':
 for h in [F(61,20),F(152219,50000)]:
  C=floor(h);U=trial(h);L=min(F(x[4]) for x in C);gap=L-F(U['U'])
  print(json.dumps(dict(h=str(h),class_floor=C,trial=U,L=str(L),gap=str(gap),thermal_T=str(gap*F(10,7)),float=[float(L),float(F(U['U'])),float(gap)])),flush=True)
