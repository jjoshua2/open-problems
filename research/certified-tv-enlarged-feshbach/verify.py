from itertools import combinations,product
from collections import defaultdict,Counter
from fractions import Fraction as F
import numpy as np
from scipy.sparse import coo_matrix
L=6;N=36;NF=13;ks=list(product(range(L),repeat=2));ix={x:i for i,x in enumerate(ks)};c=[2,1,-1,-2,-1,1];ep=[-c[x]-c[y]for x,y in ks];occ=[i for i in range(N)if ep[i]<0];un=[i for i in range(N)if ep[i]>=0];s0=sum(1<<i for i in occ)
def op(s,i,create):
 if bool(s>>i&1)==create:return None
 return s^(1<<i),(-1)**((s&((1<<i)-1)).bit_count())
def Wcol(s):
 out=defaultdict(int);o=[i for i in range(N)if s>>i&1]
 for i,j in combinations(o,2):
  x,sg=op(s,i,False);x,t=op(x,j,False);sg*=t
  for u,v in ks:
   a=ix[((ks[i][0]+u)%L,(ks[i][1]+v)%L)];b=ix[((ks[j][0]-u)%L,(ks[j][1]-v)%L)]
   z=op(x,b,True)
   if z is None:continue
   y,t=z;z=op(y,a,True)
   if z is None:continue
   y,tt=z;out[y]+=sg*t*tt*(c[u]+c[v])
 return {y:v for y,v in out.items()if v}
def kinetic(s):return sum(ep[i]for i in range(N)if s>>i&1)
def momentum(s):return tuple(sum(ks[i][q]for i in range(N)if s>>i&1)%L for q in (0,1))
def low(cut):
 B=defaultdict(list)
 for r in range(cut+1):
  for i in combinations(occ,r):
   a=-sum(ep[j]for j in i)
   if a>cut:continue
   rem=sum(1<<j for j in i)
   for j in combinations(un,r):
    if a+sum(ep[k]for k in j)>cut:continue
    s=s0^rem^sum(1<<k for k in j);B[momentum(s)].append(s)
 return {k:sorted(v)for k,v in B.items()}
import json,math
from math import lcm
cut=3;B=low(cut);assert len(B)==36 and sum(map(len,B.values()))==1879 and max(map(len,B.values()))==65
assert all(len(s)==len(set(s)) and all(kinetic(x)<=-25 and x.bit_count()==NF for x in s)for s in B.values())
# Independent particle-hole generating DP, truncated cost3 and matching removed/added count and momentum.
def excitation(sl,sg):
 dp=Counter({(0,0,0,0):1})
 for i in sl:
  cost=sg*ep[i];assert cost>=0
  old=list(dp.items())
  for (r,d,a,b),m in old:
   if d+cost<=cut and r+1<=cut:
    dp[r+1,d+cost,(a+sg*ks[i][0])%L,(b+sg*ks[i][1])%L]+=m
 return dp
left=excitation(occ,-1);right=excitation(un,1);cnt=Counter()
for (r,d,a,b),m in left.items():
 for (s,e,x,y),n in right.items():
  if r==s and d+e<=cut:cnt[(a+x)%L,(b+y)%L]+=m*n
assert cnt=={k:len(s)for k,s in B.items()}
print('P exact complete count',sum(cnt.values()),'max',max(cnt.values()),flush=True)
L10=F(-9018767,600000);old=F(-1898387,75000);targets=[(F('-24.5'),F(0)),(F('-23.5'),F(1,10))]
def cert(A,D):
 n=len(A);assert all(A[i,j]==A[j,i]for i in range(n)for j in range(n))
 Y=np.array([[float(F(int(A[i,j]),D))for j in range(n)]for i in range(n)])
 q=1<<28;R=np.rint(np.linalg.cholesky(Y-.001*np.eye(n))*q).astype(np.int64)
 norm=max(sum(int(x)**2 for x in r)for r in R);assert norm<2**62
 G=R@R.T
 margin=None
 for i in range(n):
  di=int(A[i,i])*q*q-D*int(G[i,i]);ra=sum(abs(int(A[i,j])*q*q-D*int(G[i,j]))for j in range(n)if j!=i)
  assert di>ra,(i,di,ra)
  margin=di-ra if margin is None else min(margin,di-ra)
 return F(margin,D*q*q),norm
out=[]
for k,st in sorted(B.items()):
 idx={s:i for i,s in enumerate(st)};K=np.array([kinetic(s)for s in st]);W=np.zeros((len(st),len(st)),dtype=np.int64)
 qi={};rr=[];cc=[];vv=[];qK=[]
 for j,s in enumerate(st):
  for y,z in Wcol(s).items():
   assert momentum(y)==k and y.bit_count()==NF
   if y in idx:W[idx[y],j]=z
   else:
    if y not in qi:qi[y]=len(qK);qK.append(kinetic(y));assert qK[-1]>=-24
    rr.append(qi[y]);cc.append(j);vv.append(z)
 assert np.array_equal(W,W.T);qK=np.array(qK)
 C=coo_matrix((np.array(vv,dtype=np.int64),(rr,cc)),shape=(len(qK),len(st))).tocsr()
 assert C.nnz==len(vv);mx=max(abs(int(x))for x in C.data);grams={}
 for ke in sorted(set(map(int,qK))):
  C0=C[qK==ke];assert C0.shape[0]*mx*mx<2**62
  G=(C0.T@C0).toarray();assert G.dtype==np.int64 and np.array_equal(G,G.T)
  grams[ke]=G
 row=dict(momentum=list(k),P=len(st),Qhit=len(qK),Qhist={str(e):int(sum(qK==e))for e in grams},Wmax=mx)
 for E,a in targets:
  assert E>old and (1-a)*(-24)+a*L10-E>0 and a>=0 and a<=F(1,10)
  coeff={ke:F(1,N*N)/((1-a)*ke+a*L10-E)for ke in grams}
  D=lcm(N,E.denominator,*(x.denominator for x in coeff.values()))
  A=np.diag(K.astype(object)*D)-int(E*D)*np.eye(len(st),dtype=object)+W.astype(object)*(D//N)
  for ke,G in grams.items():A-=int(coeff[ke]*D)*G.astype(object)
  mg,norm=cert(A,D);row[str(E)]={'margin':str(mg),'qnorm':str(norm),'den_bits':D.bit_length()}
 print(k,row['P'],row['Qhit'],*[float(F(row[str(E)]['margin']))for E,a in targets],flush=True);out.append(row)
print('ROWS',json.dumps(out,separators=(',',':')))
print('CERTIFIED lower/site',str(targets[0][0]/N),str(targets[1][0]/N))
