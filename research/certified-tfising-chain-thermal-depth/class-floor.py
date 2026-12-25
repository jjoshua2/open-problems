import numpy as np
from fractions import Fraction as F
from itertools import product
from math import lcm
def block(h,n,z,grid=40):
 # z number of external nearest-neighbor boundary bonds:0,1,2
 h=F(h);scale=lcm(grid,h.denominator);dim=1<<n
 s=np.arange(dim,dtype=np.int64)
 spins=np.stack([1-2*((s>>i)&1)for i in range(n)],axis=1)
 diagonal=-scale*np.sum(spins[:,:-1]*spins[:,1:],axis=1)
 flip=np.stack([s^(1<<i)for i in range(n)],axis=1)
 H=np.diag(diagonal.astype(float))
 for a in range(dim):
  H[a,flip[a]]=-int(h*scale)
 # choose exact field grid; exploit global flip & reflection on two boundary fields for speed.
 fields=[]
 if z==0:fields=[(0,0)]
 elif z==1:fields=[(a,0)for a in range(grid+1)]
 else:
  fields=[(a,b)for a in range(grid+1)for b in range(-a,a+1)] # canonical: max abs field first nonnegative
 lo=None;arg=None;floorunit=10**7;Q=10**9
 for k in range(0,len(fields),128):
  fs=fields[k:k+128];dg=np.array([diagonal-(a*scale//grid)*spins[:,0]-(b*scale//grid)*spins[:,-1]for a,b in fs],dtype=np.int64)
  A=np.repeat(H[None,:,:],len(fs),axis=0);ii=np.arange(dim);A[:,ii,ii]=dg
  val,vec=np.linalg.eigh(A)
  v=np.abs(vec[:,:,0]);v/=np.max(v,axis=1)[:,None]
  q=np.maximum(1,np.rint(v*Q)).astype(np.int64)
  assert q.min()>0 and int(q.max())*(int(np.max(np.abs(dg)))+n*int(h*scale))*floorunit<2**63
  y=dg*q-int(h*scale)*np.sum(q[:,flip],axis=2)
  # exact floors on scaled Hamiltonian rows, convert to physical denominator.
  L=np.min(np.floor_divide(y*floorunit,scale*q),axis=1)
  for (a,b),v in zip(fs,L):
   zval=F(int(v),floorunit)+F(a*a+b*b,2*grid*grid)
   if lo is None or zval<lo:lo=zval;arg=(a,b)
 # concave spectral interpolation plus quadratic Jensen gap ≤ each Δ^2/8.
 lo-=F(z,8*grid*grid)
 return lo,arg,len(fields)
def composition_floor(N,k,tab,periodic):
 # exact segment length DP. Any grouping partition reduces to contiguous segments of length≤k; overcount allowable compositions.
 dp=[None]*(N+1);dp[0]=F(0)
 for j in range(N):
  if dp[j] is None:continue
  for n in range(1,min(k,N-j)+1):
   z=2 if periodic else int(j>0)+int(j+n<N)
   v=dp[j]+tab[n,z]
   if dp[j+n]is None or v<dp[j+n]:dp[j+n]=v
 return dp[N]
import json
out={}
for h,kmax in [(F(1),6),(F(1,2),4),(F(2),6)]:
 tab={}
 for n in range(1,kmax+1):
  for z in (0,1,2):
   v,arg,num=block(h,n,z,40);tab[n,z]=v
   print('block',h,n,z,float(v/n),str(v),'arg',arg,'corners',num,flush=True)
 Tf=[min(tab[n,2]/n for n in range(1,k+1))for k in range(1,kmax+1)]
 R={'blocks':{str(k):str(v)for k,v in tab.items()},'TDL':[str(x)for x in Tf]}
 for N,P in ([(10,False),(200,False),(10,True),(32,True)]if h==1 else [(8,True),(32,True)]if h==F(1,2)else [(8,True)]):
  vals=[composition_floor(N,k,tab,P)for k in range(1,kmax+1)]
  R[str((N,P))]=list(map(str,vals));print('CLASS',h,N,P,[(k+1,float(v/N))for k,v in enumerate(vals)],flush=True)
 print('TDL',h,[(k+1,float(v))for k,v in enumerate(Tf)],flush=True)
 out[str(h)]=R
print('FINAL_JSON',json.dumps(out,separators=(',',':')))
