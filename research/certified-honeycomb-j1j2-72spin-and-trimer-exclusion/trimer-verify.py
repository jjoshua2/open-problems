import numpy as np
from fractions import Fraction as F
from itertools import product
from math import lcm,floor
from functools import lru_cache
import sympy as sp
# Three spin-half local Hamiltonian, exact Pauli matrices.
Z=np.array([[1,0],[0,-1]],np.int64);X=np.array([[0,1],[1,0]],np.int64);Y=np.array([[0,-1j],[1j,0]])
I=np.eye(2,dtype=np.int64);P=[]
for i in range(3):P.append([np.kron(np.kron(*(A if k==i else I for k in range(2))),A if i==2 else I)for A in (X,Y,Z)])
P=np.array(P,dtype=np.complex128);assert np.array_equal(P.real,np.rint(P.real))and np.array_equal(P.imag,np.rint(P.imag));PR=P.real.astype(np.int64);PI=P.imag.astype(np.int64)
# exact Hermitian integer fraction-free LDL (Gaussian integer Bareiss), leading pivots positive
def psd(R,I):
 assert np.array_equal(R,R.T)and np.array_equal(I,-I.T);n=len(R);A=[[(int(R[i,j]),int(I[i,j]))for j in range(n)]for i in range(n)]
 prev=1
 for k in range(n):
  p,q=A[k][k]
  if q!=0 or p<=0:return False
  for i in range(k+1,n):
   ar,ai=A[i][k]
   for j in range(i,n):
    br,bi=A[k][j];xr,xi=A[i][j]
    y=p*xr-(ar*br-ai*bi);z=p*xi-(ar*bi+ai*br)
    if y%prev or z%prev:raise ArithmeticError('nonintegral Bareiss')
    y//=prev;z//=prev;A[i][j]=(y,z);A[j][i]=(y,-z)
  prev=p
 return True
def solve(J,ws,target=F(-9,8),cap=300000):
 c=(3*J+1/(4*J))/2
 A=[[F(0)for _ in range(3)]for _ in range(3)]
 edges=[(0,1),(1,2),(0,2)]
 for(i,j),w in zip(edges,ws):A[i][j]=A[j][i]=w
 B=[[ (c if i==j else A[i][j]/2)for j in range(3)]for i in range(3)]
 Bs=sp.Matrix([[sp.Rational(v.numerator,v.denominator)for v in row]for row in B]);assert all(Bs[:i,:i].det()>0 for i in range(1,4))
 Ci=Bs.inv();C=[[F(int(Ci[i,j].p),int(Ci[i,j].q))for j in range(3)]for i in range(3)]
 DEN=lcm(*(w.denominator*4 for w in ws));HR=np.zeros((8,8),np.int64);HI=HR.copy()
 for(i,j),w in zip(edges,ws):
  coeff=w*DEN/4;assert coeff.denominator==1
  O=sum(P[i,k]@P[j,k]for k in range(3));HR+=int(coeff)*O.real.astype(np.int64);HI+=int(coeff)*O.imag.astype(np.int64)
 hf=(HR.astype(float)+1j*HI.astype(float))/DEN
 R=[sum(abs(v)for v in row)/2 for row in B]
 # h_0=(0,0,a), h_1=(b,0,c), h_2=(d,e,f), a,b,e≥0
 fields=[(0,2),(1,0),(1,2),(2,0),(2,1),(2,2)]
 ranges=[(F(0),R[0]),(F(0),R[1]),(-R[1],R[1]),(-R[2],R[2]),(F(0),R[2]),(-R[2],R[2])]
 Cdiag=[C[i][i]for i,k in fields]
 quadterms=[(a,b,C[i][j])for a,(i,k)in enumerate(fields)for b,(j,l)in enumerate(fields)if k==l]
 Mfloat=np.array([P[i,k]for i,k in fields])
 @lru_cache(None)
 def vertex(h):
  # exact lower chosen from floating proposal; proof via integer Bareiss, not eigenvalue assumption
  hfloat=np.array([float(x)for x in h]);A=hf-np.tensordot(hfloat,Mfloat,axes=(0,0));guess=np.linalg.eigvalsh(A)[0];cut=F(floor(guess*10**5)-1,10**5)
  for retry in range(4):
   D=lcm(DEN,cut.denominator,*(x.denominator for x in h));bound=max(int(np.abs(HR).max()),int(np.abs(HI).max()))*(D//DEN)+sum(abs(int(x*D))for x in h)+abs(int(cut*D));assert bound<2**62;ar=HR*(D//DEN);ai=HI*(D//DEN)
   for x,(i,k)in zip(h,fields):
    q=int(x*D);ar-=q*PR[i,k];ai-=q*PI[i,k]
   ar-=int(cut*D)*np.eye(8,dtype=np.int64)
   if psd(ar,ai):break
   cut-=F(1,10**4)
  else:raise RuntimeError('bad exact vertex proposal')
  q=sum(z*h[a]*h[b]for a,b,z in quadterms)
  return cut+q
 def minabs(a,b):return F(0)if a<=0<=b else min(abs(a),abs(b))
 def outside(box):
  r=[minabs(a,b)**2 for a,b in box]
  return r[0]>R[0]**2 or r[1]+r[2]>R[1]**2 or sum(r[3:])>R[2]**2
 todo=[tuple(ranges)];cells=0;skip=0;maxdepth=0
 while todo:
  box=todo.pop()
  if outside(box):skip+=1;continue
  err=sum(c*(b-a)**2/4 for c,(a,b)in zip(Cdiag,box))
  low=min(vertex(tuple(h))for h in product(*box))
  if low-err>=target:cells+=1;continue
  costs=[c*(b-a)**2 for c,(a,b)in zip(Cdiag,box)];i=max(range(6),key=lambda i:costs[i]);a,b=box[i];h=(a+b)/2
  x=list(box);y=list(box);x[i]=(a,h);y[i]=(h,b);todo.extend([tuple(x),tuple(y)])
  if vertex.cache_info().misses>cap:raise RuntimeError('bounded screen cap')
  if (cells+skip)>0 and (cells+skip)%5000==0:print('progress',str(J),list(map(str,ws)),cells,skip,len(todo),vertex.cache_info().misses,flush=True)
 print('PASS trimer fields',str(J),list(map(str,ws)),'target',target,'accepted',cells,'outside',skip,'vertices',vertex.cache_info().misses,flush=True)
 return dict(J=str(J),weights=list(map(str,ws)),target=str(target),accepted=cells,outside=skip,vertices=vertex.cache_info().misses)
if __name__=='__main__':
 for J in(F(1,4),F(3,10)):
  for ws in[(F(1),F(1),J),(F(1),J,F(0)),(J,J,J),(J,J,F(0))]:solve(J,ws)
