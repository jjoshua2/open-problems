import json,sys,itertools,time,resource
from collections import Counter
from fractions import Fraction as F
from math import floor
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.linalg import cholesky
w=json.load(sys.stdin);J=F(w['J']);nh=w['nh'];q=w['q'];mu=w['mu'];N=26
assert 0<=nh<=N and J>0 and q>0
# Exact 26 quotient r=x-5y mod26 for T1=(5,1),T2=(-1,5).
assert (5-5)%26==(-1-25)%26==0 and abs(5*5+1)==26
def coverage():
 edges={tuple(sorted((r,(r+d)%26)))for r in range(26)for d in (1,-5)}
 assert len(edges)==52 and all(sum(r in e for e in edges)==4 for r in range(26))
 c=Counter();site=Counter()
 for t in range(26):
  p=[(t+i%3-5*(i//3))%26 for i in range(9)];assert len(set(p))==9
  site.update(p)
  for k,h,z,v in w['coeff']:
   assert len(set(h+z))==len(h)+len(z)
   if k in ('K','X'):assert len(h)==2 and abs(h[0]%3-h[1]%3)+abs(h[0]//3-h[1]//3)==1 and len(z)<=2
   else:assert k=='H' and not h and 1<=len(z)<=4
   c[k,tuple(sorted(p[i]for i in h)),tuple(sorted(p[i]for i in z))]+=v
 target={('K',h,()):24*q for h in edges}
 target.update({('X',h,()):6*J*q for h in edges})
 assert {k:v for k,v in c.items()if v}==target
 assert set(site)==set(range(26)) and set(site.values())=={9}
 print('exact quotient support',len(c),'52 bonds,site count9',flush=True)
def act(s,ops):
 sign=1
 for mode,cre in ops:
  if bool(s>>mode&1)==cre:return None
  sign*=1-2*((s&((1<<mode)-1)).bit_count()%2);s^=1<<mode
 return s,sign
def state_modes(o,u):
 s=0
 for i in range(9):
  if o>>i&1:s|=1<<(2*i+(0 if u>>i&1 else 1))
 return s
def build(hole):
 E=9-hole;up=(E+1)//2
 states=[]
 for occ in itertools.combinations(range(9),E):
  for uu in itertools.combinations(occ,up):
   states.append((sum(1<<i for i in occ),sum(1<<i for i in uu)))
 fock=[state_modes(o,u)for o,u in states];ix={s:i for i,s in enumerate(fock)};loc={s:i for i,s in enumerate(states)}
 rr=[];cc=[];vv=[]
 for j,(o,u) in enumerate(states):
  s=fock[j];diag=-mu*hole;direct=Counter();alt=Counter()
  for k,edge,z,v in w['coeff']:
   if any(o>>i&1 for i in z):continue
   if k=='H':diag+=v;continue
   a,b=edge;oa,ob=o>>a&1,o>>b&1;ua,ub=u>>a&1,u>>b&1
   if k=='K':
    if oa!=ob:
     src=a if oa else b;dst=b if oa else a;sp=0 if u>>src&1 else 1
     r,sg=act(s,[(2*src+sp,False),(2*dst+sp,True)])
     direct[ix[r]]-=v*sg
     flip=(1<<a)|(1<<b)
     t=(o^flip,u^flip if sp==0 else u)
     alt[loc[t]]-=v*(-1)**((o&((1<<b)-(1<<(a+1)))).bit_count())
   else:
    if oa and ob and ua!=ub:
     diag-=2*v
     # S^+_a S^-_b or S^-_a S^+_b.
     sa=0 if ua else 1;sb=0 if ub else 1
     r,sg=act(s,[(2*b+sb,False),(2*b+1-sb,True),(2*a+sa,False),(2*a+1-sa,True)])
     direct[ix[r]]+=2*v*sg
     alt[loc[o,u^((1<<a)|(1<<b))]]+=2*v
  assert direct==alt
  rr.append(j);cc.append(j);vv.append(diag)
  for i,v in direct.items():
   if v:rr.append(i);cc.append(j);vv.append(v)
 A=coo_matrix((np.array(vv,np.int64),(rr,cc)),shape=(len(states),)*2).tocsr();A.eliminate_zeros();assert (A-A.T).nnz==0
 return A
def exact_psd(A,b):
 A=A.toarray();n=A.shape[0];A[np.diag_indices(n)]-=b
 scale=min(10000,int(np.sqrt((2**51-1)/max(1,int(abs(A).max())))))
 assert scale>0 and int(abs(A).max())*scale**2<2**52
 # untrusted numerical proposal; exact Gram with diagonal dominance remainder
 R=np.rint(cholesky(A.astype(float)-1000*np.eye(n),lower=True,check_finite=False)*scale).astype(np.int64)
 m=int(abs(R).max());assert m*m*128<2**62
 sums=np.zeros(n,np.int64)
 for j in range(0,n,128):
  r=R[:,j:j+128];sums+=np.sum(r*r,axis=1,dtype=np.int64);assert int(sums.max())<2**53
 r=R.astype(float);G=(r@r.T).astype(np.int64);D=A*scale**2-G
 assert np.array_equal(D,D.T) and int(abs(D).max())*n<2**62
 m=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1,dtype=np.int64)))
 assert m>0
 return m
coverage();cuts=[];margins=[];t=time.monotonic()
for h in range(10):
 A=build(h);n=A.shape[0]
 if 'cuts' in w:b=w['cuts'][h]
 else:
  e=float(A[0,0])if n==1 else eigsh(A.astype(float),k=1,which='SA',tol=1e-10,v0=np.random.default_rng(7+h).normal(size=n),return_eigenvectors=False)[0]
  b=floor(e)-2000
 try:m=exact_psd(A,b)
 except (AssertionError,np.linalg.LinAlgError):
  assert 'cuts' not in w;b-=5000;m=exact_psd(A,b)
 cuts.append(b);margins.append(m)
 print('hole',h,'dim',n,'cut',b,'margin',m,flush=True)
# Scalar SU2 min in minimum Sz and all hole counts. sum B = 24q H - 9mu nh.
e=F(min(cuts),24*q)+F(9*mu*nh,24*q*N)
print('CERTIFIED',json.dumps({'J':str(J),'nh':nh,'cuts':cuts,'E_site':str(e),'float':float(e),'margin':min(margins),'seconds':time.monotonic()-t,'rss':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}),flush=True)
