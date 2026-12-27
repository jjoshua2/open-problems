import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.linalg import cholesky
from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
import json,sys,time
def need(x,m):
 if not x:raise ValueError(m)
pop=np.array([i.bit_count()for i in range(1<<16)],dtype=np.int64)
par=1-2*(pop%2)
def pairmask(h):return (1<<h[0])|(1<<h[1])
def between(h):
 a,b=sorted(h);return ((1<<b)-1)^((1<<(a+1))-1)
def build(w,n):
 states=np.flatnonzero(pop==n).astype(np.int64);d=len(states);loc=np.full(1<<16,-1,dtype=np.int64);loc[states]=np.arange(d);dd=np.zeros(d,dtype=np.int64);rr=[];cc=[];vv=[]
 need(sum(abs(c)for k,h,z,c in w['coeff'])<2**50,'integer bound')
 for k,h,z,c in w['coeff']:
  if k=='Z':dd+=c*par[states&sum(1<<j for j in z)];continue
  need(k in ('K','KK'),'kind')
  hm=pairmask(h);sel=(pop[states&hm]==1)
  if k=='KK':sel&=pop[states&pairmask(z)]==1
  ix=np.flatnonzero(sel);s=states[ix];dest=s^hm;sg=par[s&between(h)]
  if k=='KK':
   sg=sg*par[dest&between(z)];dest=dest^pairmask(z);val=c*sg
  else:val=-c*sg*par[s&sum(1<<j for j in z)]
  need(np.all(loc[dest]>=0),'charge sector');rr.append(loc[dest]);cc.append(ix);vv.append(val)
 rr.append(np.arange(d));cc.append(np.arange(d));vv.append(dd)
 A=coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(d,d),dtype=np.int64).tocsr();A.eliminate_zeros();need((A-A.T).nnz==0,'Hermiticity')
 return A,states,loc
def mapf(states,loc,flipx,flipy):
 tab=[(3-i%4 if flipx else i%4)+4*(3-i//4 if flipy else i//4)for i in range(16)]
 dst=[];sg=[]
 for s in states:
  t=0;sign=1
  for i in range(16):
   if not(int(s)>>i&1):continue
   p=tab[i];sign*=(-1)**((t>> (p+1)).bit_count());t|=1<<p
  dst.append(loc[t]);sg.append(sign)
 return np.array(dst),np.array(sg,dtype=np.int64)
def blocks(A,states,loc):
 d=len(states);m=[mapf(states,loc,x,y)for x,y in ((0,0),(1,0),(0,1),(1,1))];total=0
 for (a,sa)in m:
  need(np.all(a[a]==np.arange(d)) and np.all(sa*sa[a]==1),'involution')
  D=diags(sa,dtype=np.int64);need((D@A[a,:][:,a]@D-A).nnz==0,'commute')
 x,s=m[1];y,t=m[2];z,u=m[3];need(np.all(x[y]==z)and np.all(y[x]==z)and np.all(t*s[y]==u)and np.all(s*t[x]==u),'group')
 for cx,cy in product((-1,1),repeat=2):
  char=(1,cx,cy,cx*cy);used=np.zeros(d,bool);rr=[];cc=[];vv=[];lens=[]
  for i in range(d):
   if used[i]:continue
   C=Counter()
   for (a,sa),c in zip(m,char):C[int(a[i])]+=int(sa[i])*c
   for j in C:used[j]=True
   nonzero={j:v for j,v in C.items()if v}
   if not nonzero:continue
   need(len(nonzero)==len(C) and len(set(map(abs,nonzero.values())))==1,'projector orbit')
   for j,v in nonzero.items():rr.append(j);cc.append(len(lens));vv.append(1 if v>0 else -1)
   lens.append(len(nonzero))
  if not lens:continue
  P=coo_matrix((np.array(vv,dtype=np.int64),(rr,cc)),shape=(d,len(lens))).tocsr();lens=np.array(lens,dtype=np.int64);need((P.T@P-diags(lens,dtype=np.int64)).nnz==0,'Gram diag')
  total+=len(lens);yield P.T@A@P,lens
 need(total==d,'all parity dimensions')
def psd(C,lens,b):
 A=C.toarray();N=len(lens);A[np.diag_indices(N)]-=b*lens;mx=int(np.max(np.abs(A)));scale=min(8192,math.isqrt((2**51-1)//max(1,mx)))
 need(mx*scale*scale<2**52,'scale')
 R=np.rint(cholesky(A.astype(float)-512*np.eye(N),lower=True,check_finite=False)*scale).astype(np.int64)
 # exact partial sums from int row norms and Cauchy; guard per-block multiplication.
 z=np.zeros(N,dtype=np.int64);mr=int(np.max(abs(R)));need(mr*mr*64<2**62,'dot guard')
 for k in range(0,N,64):
  x=R[:,k:k+64];z+=np.sum(x*x,axis=1,dtype=np.int64);need(int(z.max())<2**53,'exact GEMM')
 G=(R.astype(float)@R.astype(float).T).astype(np.int64);D=A*scale**2-G
 need(np.array_equal(D,D.T),'residual symmetry');need(int(np.max(abs(D)))*N<2**62,'residual sum')
 m=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1,dtype=np.int64)));need(m>0,'strict DD');return m
import math
def verify(w):
 out=[]
 for n,b in enumerate(w['B']):
  A,st,loc=build(w,n);v=[psd(C,lens,b)for C,lens in blocks(A,st,loc)];print(n,len(v),min(v),flush=True);out+=v
 need(len(out)==33,'all33 parity blocks');return min(out)
if __name__=='__main__':
 w=json.load(sys.stdin);print('PASS',verify(w))
