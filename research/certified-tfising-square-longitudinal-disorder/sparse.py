import numpy as np,json,math
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh,cg
from fractions import Fraction as F
def up_sqrt(f,S=10**15):
 assert f>=0;u=(f.numerator*S*S+f.denominator-1)//f.denominator
 k=math.isqrt(u);k+=k*k<u
 assert F(k*k,S*S)>=f
 return F(k,S)
def dot(x,y):return sum(int(a)*int(b) for a,b in zip(x,y))
def mm(A,p):
 assert int(np.max(np.asarray(np.abs(A).sum(axis=1))))*int(np.max(np.abs(p)))<2**63
 return A@p
def propose(A,scale=10**13):
 A=A.astype(float);_,V=eigsh(A,k=1,which='SA',tol=2e-14,v0=np.ones(A.shape[0]))
 p=np.rint(np.abs(V[:,0])*scale).astype(np.int64);assert min(p)>0
 return p
def cert(h,S):
 n=len(S);D=h.denominator; edges=[(i,j) for i in range(n) for j in range(i) if sum(abs(S[i][k]-S[j][k]) for k in range(2))==1]
 d=[4-sum(i in e for e in edges) for i in range(n)];center=S.index((0,0));N=1<<(n-1)
 B=[np.array([b for b in range(1<<n) if b.bit_count()%2==p],dtype=np.int64) for p in [0,1]]
 idx=[np.full(1<<n,-1,dtype=np.int64) for _ in [0,1]]
 for p in [0,1]:idx[p][B[p]]=np.arange(N)
 def H(p):
  diag=np.array([-h.numerator*(n-2*int(b).bit_count()) for b in B[p]],dtype=np.int64)
  rows=np.tile(np.arange(N),len(edges));cols=np.concatenate([idx[p][B[p]^(1<<a)^(1<<c)] for a,c in edges])
  assert min(cols)>=0
  return (diags(diag,dtype=np.int64)+coo_matrix((np.full(len(rows),-D,dtype=np.int64),(rows,cols)),shape=(N,N))).tocsr()
 A,C=H(0),H(1)
 p=propose(A);Ap=mm(A,p);Q=dot(p,p);Er=F(dot(p,Ap),D*Q)
 # exact sum numerator to avoid fraction loop
 E_num=Er.numerator;E_den=Er.denominator
 r2=F(sum((int(x)*E_den-int(y)*E_num*D)**2 for x,y in zip(Ap,p)),D*D*E_den*E_den*Q)
 tail=A[1:,1:].tocsr();o=propose(tail);mu=min(F(int(x),D*int(y)) for x,y in zip(mm(tail,o),o));assert mu>Er
 El=Er-r2/(mu-Er);eps=2*up_sqrt(r2)/(mu-Er)
 vo=propose(C);odd=min(F(int(x),D*int(y)) for x,y in zip(mm(C,vo),vo));gap=odd-Er;assert gap>0
 Zp=p[idx[0][B[1]^(1<<center)]]
 Wp=sum((d[i]*p[idx[0][B[1]^(1<<i)]] for i in range(n)),np.zeros(N,dtype=np.int64))
 z,info=cg(C.astype(float)/D-diags(np.full(N,float(Er))),Zp.astype(float),rtol=1e-14,maxiter=20000);assert info==0
 y=np.rint(z).astype(np.int64);Cy=mm(C,y)
 ry2=F(sum((int(b)*E_den-int(v)*E_num*D-int(u)*D*E_den)**2 for b,v,u in zip(Cy,y,Zp)),D*D*E_den*E_den*Q)
 val=2*F(dot(Wp,y),Q)
 err=2*sum(d)*(2*eps/gap+(Er-El)/(gap*gap)+up_sqrt(ry2)/gap)
 hi=val+err;lo=val-err
 print(json.dumps(dict(n=n,h=str(h),sites=S,edges=edges,d=d,Elo=str(El),Ehi=str(Er),mu=str(mu),odd_lower=str(odd),gap=str(gap),r2=str(r2),eps=str(eps),ry2=str(ry2),val=str(val),err=str(err),lo=str(lo),hi=str(hi),minimum_proposal=[int(min(p)),int(min(o)),int(min(vo))],float=[float(lo),float(hi),float(err)])),flush=True)
 return hi
for h,S in [(F(337,100),[(i,j) for i in range(-1,3) for j in range(-1,3)]),(F(17,5),[(i,j) for i in range(-1,3) for j in range(-1,3)]),(F(137,40),[(i,j) for i in range(-2,3) for j in range(-2,3) if abs(i)+abs(j)<=2])]:
 assert cert(h,S)<1
