from itertools import combinations,combinations_with_replacement,permutations,product
from collections import Counter,defaultdict
unit=[tuple(int(i==j)for i in range(4))for j in range(4)]
core=unit
outer=[tuple(tuple(2*a-b for a,b in zip(unit[i],unit[j]))for j in range(4)if j!=i)for i in range(4)]
V=core+[v for group in outer for v in group]
nodes=[(i,)for i in range(4)]+[tuple(V.index(v)for v in group)for group in outer]
def canonical(m):
 ans=[]
 for p in permutations(range(4)):
  for inv in (1,-1):
   W={i:tuple(inv*V[i][j]+(2 if inv==-1 and k==0 else 0)for k,j in enumerate(p))for e in m for i in e}
   z=min(W.values());a=tuple(x//2*2 for x in z);assert sum(a)==0
   ans.append(tuple(sorted(tuple(sorted(tuple(x-y for x,y in zip(W[j],a))for j in e))for e in m)))
 return min(ans)
# effective quartic gauges explicit based on exact S4 orbit nullspace
P=[tuple(p)+tuple(i+4 for i in p)for p in permutations(range(4))]
pairs=list(combinations(range(8),2));Mall=set(combinations_with_replacement(pairs,2));orb=[]
while Mall:
 m=min(Mall);o={tuple(sorted(tuple(sorted((a[i],a[j])))for i,j in m))for a in P};assert o<=Mall;Mall-=o;orb.append(sorted(o))
glist=[{0:-2,1:-2,12:1},{3:-1,6:-1,14:1}]

from fractions import Fraction as F
from math import lcm,comb,isqrt,floor
import numpy as np,time
from scipy.sparse import coo_matrix,identity,csr_matrix
from scipy.sparse.linalg import eigsh
dv=[F(-7983,10**6),F(-32942,10**6),F(-17642,10**6),F(10859,10**6)]
W=F(1364,5280)+dv[0];U=F(438,5280)+dv[1];Wper=F(200,5280)-dv[0]/2-dv[1]
assert W+2*U+2*Wper==F(1,2)
TARGET=F('-1.637')
def build(abc):
 h3=len(abc)==3;sp0=[1]*4+list(abc);nsite=len(sp0)
 # Local central terms multiplied 3/4 in omitted arm proof, one-arm terms unchanged.
 C=defaultdict(F)
 for e in combinations(range(4),2):C[(e,)]+=W*(F(3,4)if h3 else 1)
 for i in range(len(abc)):C[((i,4+i),)]+=U
 for z,g in zip(glist,dv[2:]):
  for col,k in z.items():
   for m in orb[col]:
    out={i for e in m for i in e if i>=4};assert len(out)<=1
    if any(i>=nsite for i in out):continue
    C[m]+=g*k*(F(3,4)if h3 and not out else 1)
 const=Wper*sum(F(a*(a+1),2)-3 for a in abc)
 D=lcm(const.denominator,*( (w/ (2 if len(m)==1 else 8)).denominator for m,w in C.items()))
 # unnormalized |s,m>= (S^-)^(s-m)/(s-m)! |s,s>, norm squared binomial.
 ss=np.array([t for t in product(*(range(-a,a+1)for a in sp0))if sum(t)==0],dtype=np.int16)
 ns=len(ss);width=np.array([2*a+1 for a in sp0],dtype=np.int64);stride=np.array([int(np.prod(width[i+1:]))for i in range(nsite)],dtype=np.int64)
 ids=(ss+np.array(sp0))@stride;assert np.all(ids[1:]>ids[:-1])
 metric=np.ones(ns,dtype=np.int64)
 for i,s in enumerate(sp0):metric*=np.array([comb(2*s,s-int(m))for m in ss[:,i]],dtype=np.int64)
 assert max(metric)<2**31
 cache={}
 def X(e):
  if e in cache:return cache[e]
  i,j=e;r=[np.arange(ns)];c=[np.arange(ns)];v=[2*ss[:,i].astype(np.int64)*ss[:,j]]
  for d in(-1,1):
   q=np.flatnonzero((np.abs(ss[:,i]+d)<=sp0[i])&(np.abs(ss[:,j]-d)<=sp0[j]));m=ss[q]
   k=ids[q]+d*(stride[i]-stride[j]);p=np.searchsorted(ids,k);assert np.array_equal(ids[p],k)
   v.append(((sp0[i]+d*m[:,i]+1)*(sp0[j]-d*m[:,j]+1)).astype(np.int64));r.append(p);c.append(q)
  X0=coo_matrix((np.concatenate(v),(np.concatenate(r),np.concatenate(c))),shape=(ns,ns)).tocsr()
  cache[e]=X0;return X0
 # Integer unnormalized exact sparse matrix; conservative global row/entry intermediary bound.
 # 2X integer row and column sums <= 2s_i*s_j + 2*(2s_i+1)*(2s_j+1) <=116 for all spins<=3.
 assert sum(abs(int(w*D/(2 if len(m)==1 else 8)))* (116 if len(m)==1 else 2*116**2)for m,w in C.items())+abs(int(const*D))<2**55
 A=identity(ns,dtype=np.int64,format='csr')*int(const*D)
 for m,w in C.items():
  if len(m)==1:
   k=w*D/2;assert k.denominator==1;A+=int(k)*X(m[0])
  else:
   k=w*D/8;assert k.denominator==1;x,y=map(X,m);A+=int(k)*(x@y+y@x)
 A.eliminate_zeros()
 R= A.tocoo()
 # detailed balance exact metric Hermitian
 assert int(np.abs(R.data).max())*int(max(metric))<2**62
 Ma=A.multiply(metric[:,None]).tocsr();assert (Ma-Ma.T).nnz==0
 mid=R.data.astype(float)/D*np.sqrt(metric[R.row]/metric[R.col])
 H=coo_matrix((mid,(R.row,R.col)),shape=(ns,ns)).tocsr()
 assert np.max(np.abs((H-H.T).data),initial=0)<1e-10
 return D,metric,R,H,ss,sp0,ids,stride

def geom():
 # Exact expansion of effective products into physical symmetrized products.
 def ex(m):
  a,b=m;C=Counter()
  for i,j in product(nodes[a[0]],nodes[a[1]]):
   for k,l in product(nodes[b[0]],nodes[b[1]]):C[tuple(sorted((tuple(sorted((i,j))),tuple(sorted((k,l))))))]+=1
  return C
 for z in glist:
  C=Counter()
  for j,k in z.items():
   for m in orb[j]:
    assert sum(1 for i in {i for pair in m for i in pair}if i>=4)<=1
    for e,n in ex(m).items():C[e]+=k*n
  D=Counter()
  for m,k in C.items():
   typ='square'if m[0]==m[1]else 'sym'if set(m[0])&set(m[1])else 'disjoint'
   D[typ,canonical(m)]+=k
  assert not any(D.values())
  # Independent finite literal operator folding on all ring-compatible tori, not sample state.
  for L in (3,4):
   E=Counter()
   # Once collapsed to canonical keys, check physical affine congruence without using canonical:
   # expand all group images and translations on 4D diamond physical sites (first3 mod2L).
   for p0 in permutations(range(4)):
    for inv in (1,-1):
     W0=[tuple(inv*v[j]+(2 if inv==-1 and k==0 else 0)for k,j in enumerate(p0))for v in V]
     # global transformations permute A/B and diamond bonds; coordinate sum1.
     assert all(sum(w)==1 and sum(t%2 for t in w)==1 for w in W0)
     for a in product(range(L),repeat=3):
      im=[tuple((w[i]+2*a[i])%(2*L)for i in range(3))for w in W0];assert len(set(im))==16
      for m,k in C.items():E[tuple(sorted(tuple(sorted((im[i],im[j])))for i,j in m))]+=k
   assert not any(E.values())
   print('literal global quartic zero gauge',L,len(E),flush=True)
 # Base H4 physical weighted cover exactly from 4D diamond tetra, explicit all translates of both sublattices.
 den=lcm(W.denominator,U.denominator,Wper.denominator)
 def trunc(v,L):return tuple(z%(2*L)for z in v[:3])
 local=Counter()
 for i,j in combinations(range(4),2):local[tuple(sorted((i,j)))]+=int(W*den)
 for i in range(4):
  for j in nodes[4+i]:local[tuple(sorted((i,j)))]+=int(U*den)
  for j,k in combinations(nodes[4+i],2):local[tuple(sorted((j,k)))]+=int(Wper*den)
 assert len(local)==30
 for L in (3,4):
  actual=Counter()
  for a in product(range(L),repeat=3):
   x=(*a,-sum(a));A=[tuple(2*z+y for z,y in zip(x,e))for e in unit]
   b=tuple(z+y for z,y in zip(x,unit[0]));B=[tuple(2*z-y for z,y in zip(b,e))for e in unit]
   for T in (A,B):
    for i,j in combinations(T,2):actual[tuple(sorted((trunc(i,L),trunc(j,L))))]+=1
  assert len(actual)==12*L**3 and set(actual.values())=={1}
  E=Counter()
  for inv in (1,-1):
   for a in product(range(L),repeat=3):
    im=[tuple((inv*w[i]+(2 if inv==-1 and i==0 else 0)+2*a[i])%(2*L)for i in range(3))for w in V]
    assert len(set(im))==16
    for (i,j),k in local.items():E[tuple(sorted((im[i],im[j])))]+=k
  assert set(E)==set(actual)and set(E.values())=={F(den,2)}
  print('literal weighted base diamond cover',L,len(E),flush=True)
def symblocks(abc,D,metric,R,H,ss,sp0,ids,stride):
 N=len(metric);ns=len(sp0);gen=[]
 # global m reflection, then disjoint simultaneous swaps of identical outer labels.
 target=(-ss+np.array(sp0))@stride;z=np.searchsorted(ids,target);assert np.array_equal(ids[z],target);gen.append(z)
 groups=defaultdict(list)
 for i,a in enumerate(abc):groups[a].append(i)
 for a in groups.values():
  for i,j in zip(a[::2],a[1::2]):
   p=list(range(ns));p[i],p[j]=p[j],p[i];p[4+i],p[4+j]=p[4+j],p[4+i]
   target=(ss[:,p]+np.array(sp0))@stride;z=np.searchsorted(ids,target);assert np.array_equal(ids[z],target);gen.append(z)
 for z in gen:
  assert np.array_equal(z[z],np.arange(N))and np.array_equal(metric[z],metric)
  A=R.tocsr();assert (A[z][:,z]-A).nnz==0
 gs=[np.arange(N)]
 for z in gen:
  assert all(np.array_equal(z[a],a[z])for a in gs);gs += [z[a]for a in gs]
 assert len(gs)==2**len(gen)
 imgs=np.stack(gs);rep=imgs.min(axis=0);which=imgs.argmin(axis=0)
 m=np.bincount(rep,minlength=N);reps=np.flatnonzero(m)
 assert int(np.max(np.abs(R.data)))*int(max(metric))*len(gs)**2<2**61
 seen=0
 for mask in range(len(gs)):
  chi=np.array([(-1)**((mask&j).bit_count())for j in range(len(gs))])
  sign=chi[which];good=~np.any((imgs==rep[None,:])&(chi[:,None]!=sign[None,:]),axis=0)
  rr=reps[good[reps]];n=len(rr)
  if not n:continue
  seen+=n
  num=np.full(N,-1);num[rr]=np.arange(n);index=num[rep];assert np.array_equal(index>=0,good)
  ok=good[R.row]&good[R.col]
  x,y=R.row[ok],R.col[ok]
  vals=R.data[ok]*metric[x]*sign[x]*sign[y]
  B=coo_matrix((vals,(index[x],index[y])),shape=(n,n),dtype=np.int64).tocsr();B.eliminate_zeros()
  assert (B-B.T).nnz==0
  gg=metric[rr]*m[rr]
  # Exact congruence of original unnormalized basis with signed orbit sums.
  yield mask,B.tocoo(),gg
 assert seen==N
def cert(abc,lower):
 D,metric,R,H,ss,sp0,ids,stride=build(abc)
 S=1<<48;Q=1<<24;out=[]
 # rigorous endpoint for normalized orbit quadratic form, B/(D sqrt(g_i g_j)).
 for mask,B,gg in symblocks(abc,D,metric,R,H,ss,sp0,ids,stride):
  n=len(gg);E=defaultdict(lambda:[0,0])
  for i,j,a in zip(B.row,B.col,B.data):
   a=int(a);i=int(i);j=int(j)
   num=a*a*S*S;den=D*D*int(gg[i])*int(gg[j]);x=isqrt(num//den);y=x+(x*x*den<num)
   E[i,j]=[x,y]if a>=0 else[-y,-x]
  z=F(lower)*S;lo=z.numerator//z.denominator;hi=-(-z.numerator//z.denominator)
  for i in range(n):E[i,i][0]-=hi;E[i,i][1]-=lo
  assert all(E[j,i]==v for(i,j),v in list(E.items()))
  r,c=map(np.array,zip(*E));ll,hh=map(lambda v:np.array(v,dtype=np.int64),zip(*E.values()))
  mid=(ll.astype(float)+hh.astype(float))/(2*S);A0=coo_matrix((mid,(r,c)),shape=(n,n)).toarray(order='F')
  # fixed slack half the conservative H3 rounding reserve, much smaller than H4 margin
  slack=5e-5
  A0.flat[::n+1]-=slack
  L=np.rint(np.linalg.cholesky(A0)*Q);del A0
  assert np.isfinite(L).all() and np.max(np.abs(L))<2**30
  V=L.astype(np.int64);norms=[sum(int(x)**2 for x in row)for row in V];maxnorm=max(norms)
  assert maxnorm<2**53
  # Standard binary64 integer-exact Gram: every abs dot sum bounded by Cauchy <2^53.
  # Full representable integer products and absolute partial sums ensure exactness under ordinary binary64 arithmetic, independent of summation order.
  # Direct Python-int spot checks below supplement the Cauchy guard.
  P=L@L.T
  assert np.isfinite(P).all()and np.array_equal(P,np.rint(P))
  Rr=P.astype(np.int64);del P
  assert np.array_equal(Rr,Rr.T)
  for ii,jj in [(0,0),(n-1,n-1),(0,n-1),(n//2,n//3)]:
   assert Rr[ii,jj]==sum(int(a)*int(b)for a,b in zip(V[ii],V[jj]))
  d=r==c;a=Rr[r,c].copy();ld=np.empty(n,dtype=np.int64);ld[r[d]]=ll[d]-a[d];assert len(set(r[d]))==n
  assert maxnorm+int(max(np.max(np.abs(ll)),np.max(np.abs(hh))))<2**62
  np.abs(Rr,out=Rr);Rr[r[~d],c[~d]]=np.maximum(np.abs(ll[~d]-a[~d]),np.abs(hh[~d]-a[~d]))
  Rr.flat[::n+1]=0;assert n*int(Rr.max())+int(np.abs(ld).max())<2**63
  margin=int((ld-Rr.sum(axis=1,dtype=np.int64)).min())
  assert margin>=0,(abc,mask,n,margin)
  out.append((n,margin,maxnorm))
 print('exact sector',abc,'total',len(metric),'blocks',len(out),'maxdim',max(x[0]for x in out),'minmargin',min(x[1]for x in out),'maxnorm',max(x[2]for x in out),'lower',str(lower),flush=True)
 return F(lower)
if __name__=='__main__':
 geom();start=time.monotonic()
 rng=np.random.default_rng(772)
 h3={}
 for a in combinations_with_replacement(range(4),3):
  *_,H,ss,sp0,ids,stride=build(a);v=eigsh(H,k=1,which='SA',v0=rng.normal(size=len(ss)),tol=1e-9,return_eigenvectors=False)[0]
  h3[a]=cert(a,F(floor(v*10**5)-20,10**5))
 direct=[];trans=[]
 for a in combinations_with_replacement(range(4),4):
  lb=sum(h3[a[:i]+a[i+1:]]for i in range(4))/3
  if lb<TARGET:cert(a,TARGET);direct.append(a)
  else:trans.append(a);print('exact omitted-arm transfer',a,str(lb),flush=True)
 assert len(h3)==20 and len(direct)+len(trans)==35
 print('PASS all sectors H3',len(h3),'direct',len(direct),'transfer',len(trans),'floor',str(TARGET),'raw',str(4*TARGET),'seconds',time.monotonic()-start)
