import itertools as it
from collections import defaultdict,Counter
import numpy as np
from scipy.sparse import coo_matrix,diags
from gauges_plaquette import build as oldbuild
from prior_cluster import basis,pos
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
from fractions import Fraction as F
import json,time,sys
# D4 symmetrized orbit contrast: pair and spectator roles distinguished.
def image(p,x):
 a,b=p
 if x&1:a,b=b,a
 if x&2:a=-a
 if x&4:b=-b
 return a,b
def can(k,a,b,trans):
 out=[]
 for x in range(8):
  h=[image(pos[i],x) for i in a];z=[image(pos[i],x) for i in b];s=h+z
  t=(min(i for i,j in s),min(j for i,j in s)) if trans else (min(i for i,j in [image(p,x)for p in pos]),min(j for i,j in [image(p,x)for p in pos]))
  out.append((k,tuple(sorted((i-t[0],j-t[1]) for i,j in h)),tuple(sorted((i-t[0],j-t[1]) for i,j in z))))
 return min(out)
terms=[]
for k in ['Kzz','zzzz']:
 for h in it.combinations(range(9),2) if k=='Kzz' else [()]:
  if h and sum(abs(a-b)for a,b in zip(pos[h[0]],pos[h[1]]))!=1:continue
  for z in it.combinations([i for i in range(9)if i not in h],4-len(h)):
   p=[pos[i] for i in h+z]
   # compact support; 3x3; at most 2x3 or 3x2
   ext=[max(a)-min(a)for a in zip(*p)]
   if min(ext)>1:continue
   terms.append((k,h,z))
G=defaultdict(lambda:defaultdict(list))
for k,h,z in terms:G[can(k,h,z,True)][can(k,h,z,False)].append((k,h,z))
gauges=[]
from math import gcd
for g in G.values():
 l=list(g.values())
 for a in l[1:]:
  b=l[0];d=gcd(len(a),len(b));gauges.append([(k,h,z,len(b)//d)for k,h,z in a]+[(k,h,z,-len(a)//d)for k,h,z in b])
print('new gauge count',len(gauges),flush=True)
for L,M in [(5,5),(8,10),(4,4)]:
 for g in gauges:
  c=Counter()
  for a,b in it.product(range(L),range(M)):
   for k,h,z,v in g:
    def s(ix):return tuple(sorted(((a+pos[i][0])%L,(b+pos[i][1])%M)for i in ix))
    c[k,s(h),s(z)]+=v
  assert all(v==0 for v in c.values())
def build(ne):
 T=oldbuild(ne); b=basis(ne);N=len(b);a,d=np.array(b,dtype=np.int64).T
 ix=np.full(512*512,-1,np.int64);ix[a*512+d]=np.arange(N);pop=np.array([i.bit_count()for i in range(512)])
 A=np.array([(a>>i)&1 for i in range(9)]);B=np.array([(d>>i)&1 for i in range(9)]);z=A+B-1;ar=np.arange(N)
 for g in gauges:
  diag=np.zeros(N,np.int64);R=[];C=[];V=[]
  for k,h,s,v in g:
   fac=v*np.prod(z[list(s)],axis=0)
   if k=='zzzz':diag+=fac;continue
   i,j=h;mm=(1<<i)|(1<<j);between=((1<<j)-1)^((1<<(i+1))-1)
   for mask,u,w,spin in ((A[i]!=A[j],a^mm,d,a),(B[i]!=B[j],a,d^mm,d)):
    dest=ix[u[mask]*512+w[mask]];assert np.all(dest>=0)
    val=-(-1)**pop[spin[mask]&between]*fac[mask];keep=val!=0
    R.append(dest[keep]);C.append(ar[mask][keep]);V.append(val[keep])
  if R:X=coo_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),shape=(N,N),dtype=np.int64).tocsr()
  else:X=diags(diag,dtype=np.int64,format='csr')
  X.eliminate_zeros();assert (X-X.T).nnz==0
  T.append(X)
 return T

from scipy.sparse import eye
from prior_cluster import geometry,reflect_sector
from prior_gauge_joint import gauges as old_gauges
from gauges_plaquette import plaquette_orbits
from kinetic_floor import floor_K
from math import floor
import resource
def gram_residual(A,buffer):
 # Generate a candidate integer Gram with a positive diagonal reserve; exact arithmetic
 # verifies the decomposition, even if the Cholesky proposal itself is imperfect.
 assert np.array_equal(A,A.T) and A.dtype==np.int64
 S=2**14
 maxdiag=int(np.max(np.diag(A)));assert maxdiag>0
 while maxdiag*S*S>=2**52 and S>1:S//=2
 assert maxdiag*S*S<2**53
 raw=np.rint(np.linalg.cholesky(A.astype(float)-np.eye(len(A))*buffer)*S)
 assert np.all(np.isfinite(raw)) and np.max(abs(raw))<2**31
 R=raw.astype(np.int64)
 sums=np.zeros(len(R),dtype=np.int64)
 for k in range(0,len(R),256):
  x=R[:,k:k+256];assert int(np.max(abs(x)))**2*x.shape[1]<2**63
  v=np.sum(x*x,axis=1);assert int(v.max())<2**53 and int(sums.max())<2**53
  sums+=v
 rowmax=int(sums.max());assert rowmax<2**53
 Q=R.astype(float)@R.astype(float).T
 assert np.array_equal(Q,np.rint(Q)) and np.max(abs(Q))<2**53
 assert int(np.max(abs(A)))*S*S+rowmax<2**63
 D=A*S*S-Q.astype(np.int64)
 assert np.array_equal(D,D.T) and int(np.max(abs(D)))*len(D)*2<2**63
 m=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)))
 return D,dict(scale=S,rowmax=rowmax,buffer=buffer,margin=m)

def verify(A):
 # A failed first-level diagonal-dominance test does not establish non-PSD.
 # If needed, certify the exact residual by a second Gram and exact positive
 # diagonal dominance: A*S1²=R1R1^T+D1, D1*S2²=R2R2^T+D2.
 # All candidate choices untrusted; no result accepted without strict final DD.
 for buffer in (500,1000,1500,2000,2200):
  try:D,first=gram_residual(A,buffer)
  except (AssertionError,np.linalg.LinAlgError):continue
  if first['margin']>0:return [first]
  diagonal=int(np.min(np.diag(D)))
  if diagonal<=0:continue
  for b2 in sorted(set(max(1,diagonal//k) for k in (8,16,32,64)),reverse=True):
   try:D2,second=gram_residual(D,b2)
   except (AssertionError,np.linalg.LinAlgError):continue
   if second['margin']>0:return [first,second]
 raise RuntimeError('no exact PSD proof found for candidate block')

from prior_cluster import geometry
# local density field; one factor per unordered NN bond. Each edge appears six times.
from prior_cluster import geometry
def density(ne):
 b=basis(ne);a,d=np.array(b,np.int64).T
 n=np.array([((a>>i)&1)+((d>>i)&1)for i in range(9)])
 value=sum(n[i]*n[j]for i,j,_ in geometry()[0]);alt=np.zeros(len(b),dtype=np.int64)
 edges=[(i,j)for i in range(9)for j in range(i+1,9)if abs(i//3-j//3)+abs(i%3-j%3)==1];assert len(edges)==12
 for i,j in edges:
  for x in (a,d):
   for y in (a,d):alt+=((x>>i)&1)*((y>>j)&1)
 assert np.array_equal(value,alt)
 return diags(value,dtype=np.int64,format='csr')

if __name__=='__main__':
 assert __debug__
 P=json.load(sys.stdin);q=P['q'];p=P['p'];u=P['U'];v=F(P['v']);fv=v*q;assert fv.denominator==1;fv=int(fv)
 assert len(p)==30+len(gauges) and all(type(v)is int for v in p) and q>0
 alpha=F(4*p[0]+8*p[1],12*q);mu=F(4*p[5]+4*p[6]+p[7],6*q)
 assert 0<=alpha<=1 and 4*p[2]+4*p[3]+p[4]==6*q*u
 for L,M in [(5,5),(5,7),(8,10),(4,4)]:
  cov=Counter();uc=Counter();mc=Counter();gc=[Counter()for _ in range(3)];pc=Counter();fc=Counter()
  for x,y in it.product(range(L),range(M)):
   s=[((x+i)%L,(y+j)%M)for i,j in pos];assert len(set(s))==9
   for i,j,t in geometry()[0]:
    e=tuple(sorted((s[i],s[j])));cov[e]+=p[t];fc[e]+=fv
   for i,t in enumerate(geometry()[1]):uc[s[i]]+=p[2+t];mc[s[i]]+=p[5+t]
   for i,j,t,g in old_gauges():gc[t][tuple(sorted((s[i],s[j])))]+=g
   for i,j,k,l,g in plaquette_orbits():pc[tuple(sorted((s[i],s[j]))),tuple(sorted((s[k],s[l])))]+=g
  G={tuple(sorted(((x,y),((x+dx)%L,(y+dy)%M))))for x,y in it.product(range(L),range(M))for dx,dy in [(1,0),(0,1)]}
  assert len(G)==2*L*M and cov=={k:6*q*alpha for k in G} and fc=={k:6*fv for k in G}
  assert uc=={k:6*q*u for k in it.product(range(L),range(M))}
  assert mc=={k:6*q*mu for k in it.product(range(L),range(M))}
  assert all(all(v==0 for v in C.values())for C in gc) and all(v==0 for v in pc.values())
  print('exact base and added support sums',L,M,flush=True)
 K={F(z['n']):F(z['lower'])for z in json.load(open('kinetic_floors.json'))}
 for z in json.load(open('kinetic_floors.json')):
  n=F(z['n'])
  if n in (F(3,10),F(1,2),F(3,5),F(3,4),F(4,5),F(7,8)):
   assert K[n]<=floor_K(n,F(z['mu']))
 cuts=[];marg=[];t=time.monotonic()
 for ne in range(19):
  T=build(ne);N=T[0].shape[0];B=density(ne);bound=sum(abs(w)*int(np.max(abs(A.data),initial=0))for w,A in zip(p,T))+abs(fv)*int(np.max(abs(B.data),initial=0))
  assert bound*2*N*N<2**63
  H=fv*B+sum(int(w)*A for w,A in zip(p,T)if w);assert (H-H.T).nnz==0
  if 'cuts' in P:b=P['cuts'][ne]
  else:
   e=float(H[0,0])if N==1 else eigsh(H.astype(float),k=1,which='SA',tol=1e-10,v0=np.random.default_rng(73+ne).normal(size=N),ncv=24,return_eigenvectors=False)[0]
   b=floor(e)-2500
  assert abs(b)*2*N*N<2**63;cuts.append(b);count=0
  for sec,A in reflect_sector(ne,H-b*eye(N,dtype=np.int64,format='csr')):
   levels=verify(A);m=levels[-1]['margin'];marg.append(m);count+=1
  print('PSD',ne,N,count,'cut',b,'margin',min(marg),flush=True)
 assert len(marg)==125 and min(marg)>0
 E=[F(c,q)for c in cuts]
 rows=[]
 for n in sorted(K):
  x=9*n;L,a,b=min((E[i]if i==j else ((j-x)*E[i]+(x-i)*E[j])/(j-i),i,j)for i in range(19)for j in range(i,19)if i<=x<=j)
  out=L/6+mu*n+(1-alpha)*K[n];rows.append(dict(n=str(n),lower=str(out),hull=[a,b],decimal=float(out)))
 print('FINAL',json.dumps(dict(U=u,v=str(v),p=p,q=q,cuts=cuts,alpha=str(alpha),mu=str(mu),rows=rows,margins=len(marg),minmargin=min(marg),seconds=time.monotonic()-t,rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)),flush=True)
