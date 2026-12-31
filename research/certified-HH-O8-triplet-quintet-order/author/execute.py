import os,time,json,hashlib,math,itertools,struct,resource
from pathlib import Path
from fractions import Fraction
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
t0=time.monotonic(); S=10**24; D=10**12; F=10**6; E=-10068526140711; M=9
P=Path('proof'); I=Path('inputs')
def sha(b):return hashlib.sha256(b).hexdigest()
def gsha(b):return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def load(name,pin=None):
 b=(I/name).read_bytes()
 if pin:assert gsha(b)==pin,(name,gsha(b),pin)
 return json.loads(b)
def dum(name,x): (P/name).write_text(json.dumps(x,indent=2,default=lambda o:str(o))+'\n')
def guard():
 av=int(next(x.split()[1] for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))
 rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
 assert av>=1048576 and rss<1.5*2**30 and time.monotonic()-t0<1760,(av,rss)
def stop(reason,**kw):
 dum('result.json',dict(status='NONWIN',reason=reason,elapsed=time.monotonic()-t0,**kw)); print(reason,kw,flush=True);raise SystemExit(0)
assert sha(Path('DESIGN.md').read_bytes())=='1f67de0268917357bee32d2a8e89f037671c45552ea13461100bc859f03ff97f'
source=load('source.json','e42abdcb54ce5d181de605346083d15165b73c1d')
assert source['model']=='HubbardHolstein' and source['n_sites']==8 and source['boundary']=='O'
assert source['params']==dict(t=1,U=8,w=.25,g=.5,spinless=False,N_up=4,N_dn=4)
windex=load('witness-index.json','9331bbf06f4609c6cd4204ce9ace7a12ce056a2a')
prior=load('results.json','b3694e36af09820ba7af42f4dca48e3e992c0829')
def masks(n):return [i for i in range(256) if i.bit_count()==n]
def words(m):return [a|b<<8 for a in masks(4+m) for b in masks(4-m)]
def op(w,f,t):
 if not (w>>f&1) or w>>t&1:return
 y=w^(1<<f);s=(-1)**((w&((1<<f)-1)).bit_count()+(y&((1<<t)-1)).bit_count())
 return y|(1<<t),s
def make(m):
 W=words(m); ix={x:i for i,x in enumerate(W)}; ds=[((w&255)&(w>>8)).bit_count() for w in W]; adj=[]
 for x in W:
  a=[]
  for s in (0,8):
   for j in range(7):
    for f,t in [(s+j,s+j+1),(s+j+1,s+j)]:
     z=op(x,f,t)
     if z is not None:
      assert z[1]==1 and z[0] in ix;a.append(ix[z[0]])
  assert len(set(a))==len(a);adj.append(a)
 for i,a in enumerate(adj):
  assert all(i in adj[j] for j in a)
 return W,ix,ds,adj
def witness(m):
 q=[]
 for x in windex:
  if x['m']==m:
   assert len(q)==x['start'];a=load(x['name'],x['sha']);assert len(a)==x['count'];q.extend(map(int,a))
 assert all(x>0 for x in q);return q
# original pure triplet comparator; exact highest weight projection, no new trial.
W1,_,d1,a1=make(1);q1=witness(1);assert len(W1)==len(q1)==3136
W2,idx,ds,adj=make(2);assert len(W2)==784 and sum(map(len,adj))==4704
raise_links=[]
for w in W1:
 a=[]
 for j in range(8):
  z=op(w,j+8,j)
  if z:a.append((idx[z[0]],z[1]))
 raise_links.append(a)
assert sum(map(len,raise_links))==3528
def rais(q):
 v=[0]*784
 for i,l in enumerate(raise_links):
  for j,s in l:v[j]+=s*q[i]
 return v
for k in (4,10,18):
 v=rais(q1);q1=[k*x-sum(s*v[j] for j,s in l) for x,l in zip(q1,raise_links)]
assert not any(rais(q1)) and any(q1)
norm=sum(x*x for x in q1);ke=-sum(q1[i]*q1[j] for i,l in enumerate(a1) for j in l);doc=sum(x*x*d for x,d in zip(q1,d1));num=ke+8*doc-8*norm
ceil=lambda a,b:-((-a)//b)
U=ceil(num*D,norm);assert U==-10073526140711 and E-U==5000000000
old=prior['projected'][0];assert [str(norm),str(ke),str(doc),str(num),str(U)]==[old[k] for k in ('N','T','Di','E','U')]
dum('prior-comparator.json',dict(N=str(norm),T=str(ke),Di=str(doc),E=str(num),U=str(U),target=E,raiseLinks=3528,scope='pure S1 tensor shifted vacuum'))
n=len(W2)
def rev(w):return int(f'{w&255:08b}'[::-1],2)|int(f'{w>>8:08b}'[::-1],2)<<8
def ph(w):return (255^(w>>8))|((255^(w&255))<<8)
re=np.array([idx[rev(w)] for w in W2]);phm=np.array([idx[ph(w)] for w in W2])
assert np.array_equal(re[re],np.arange(n)) and np.array_equal(phm[phm],np.arange(n)) and np.array_equal(re[phm],phm[re])
for i,a in enumerate(adj):
 for v in (re,phm):
  assert ds[i]==ds[v[i]] and sorted(int(v[j]) for j in a)==sorted(adj[v[i]])
# knots: exact directed lower floors.
q6=witness(2);assert len(q6)==n
Kmat=np.zeros((n,n))
for i,a in enumerate(adj):Kmat[i,a]=-1.
knots={}
for u in [0,2,4,5,6,7,8]:
 guard()
 if u==6:q=q6
 else:
  mat=Kmat.copy();mat[np.diag_indices(n)]=u*np.asarray(ds)
  _,v=la.eigh(mat,subset_by_index=[0,0],driver='evr',check_finite=True)
  v=v[:,0];v*=1 if v.sum()>0 else -1
  v=(v+v[re]+v[phm]+v[re[phm]])/4
  # orbit canonical rounding: identical by min orbit index
  root=np.minimum.reduce([np.arange(n),re,phm,re[phm]])
  v=v[root];v*=1e12/v.max()
  if np.any(v<=0) or not np.isfinite(v).all():stop('nonpositive_knot_proposal',u=u)
  q=[int(math.floor(x+.5)) for x in v]
  if min(q)<=0:stop('nonpositive_rounded_knot',u=u)
 rows=[(u*d*q[i]-sum(q[j] for j in adj[i]),q[i]) for i,d in enumerate(ds)]
 lo=min(x*D//y for x,y in rows)
 if u==6:assert lo-8*D==-10172757281178
 knots[u]=lo
 dum(f'knot-{u}.json',dict(u=u,lower=lo,q=[str(x) for x in q],rowFractions=[[str(x),str(y)] for x,y in rows]))
 print('knot',u,lo,flush=True)
def lam(u):
 if u<0:return knots[0]+2*u
 if u>=8*D:return knots[8]
 kk=list(knots)
 for a,b in zip(kk,kk[1:]):
  if u<=b*D:return (knots[a]*(b*D-u)+knots[b]*(u-a*D))//((b-a)*D)
def Ueff(z):return 8*D-ceil(z*500001000000,D)
def ratio(r,d):return ceil((r+1)*D*D,d)
a=D;z100=ratio(100,101*D//4-a);g=-E-8*D+lam(Ueff(z100))+a;top=-E-8*D+lam(8*D)+a
if min(g,top)<=0:stop('affine_tail_guard',guard=g,top=top)
d=100*D//4-a;tail=[]
for r in range(99,M,-1):
 z=ratio(r,d);u=Ueff(z);d=r*D//4-E-8*D+lam(u);tail.append(dict(r=r,z=z,u=u,d=d))
 if d<=0:stop('tail_pivot',r=r,d=d)
z=ratio(M,d)
assert len(tail)==90
dum('tail.json',dict(E=E,top=top,guard=g,z100=z100,zM=z,rows=tail))
print('tail',z,g,flush=True)
def rec(v,left):
 if len(v)==4:yield tuple(v);return
 for c in range(left+1):yield from rec(v+[c],left-c)
occ=list(rec([],M));K=len(occ);assert K==715
oi={v:i for i,v in enumerate(occ)};ranks=[sum(v) for v in occ];wt=[math.prod(math.factorial(c) for c in v) for v in occ];rot=np.array([oi[v[::-1]] for v in occ])
up=[];dn=[]
for v in occ:
 up.append([oi[tuple(w+int(j==k) for j,w in enumerate(v))] if sum(v)<M else -1 for k in range(4)])
 dn.append([oi[tuple(w-int(j==k) for j,w in enumerate(v))] if v[k] else -1 for k in range(4)])
for k,v in enumerate(occ):
 assert rot[rot[k]]==k
 for j in range(4):
  if up[k][j]>=0:assert dn[up[k][j]][j]==k and wt[up[k][j]]==wt[k]*(v[j]+1)
def croot(x):
 n=math.isqrt(x);return n+(n*n!=x)
src=[]
for i,w in enumerate(W2):
 c=[((w>>j)&1)+((w>>(8+j))&1)-1 for j in range(8)]
 assert sum(c)==0 and sum(x*x for x in c)==2*ds[i]
 gs=[croot(F*F*sum(c[j]**2 for j in range(k,8,4))//4) for k in range(4)]
 assert sum(g*g for g in gs)<=500001*ds[i]*10**6
 assert all((g-1)**2*4 < F*F*sum(c[j]**2 for j in range(k,8,4))<=g*g*4 if g else not any(c[j] for j in range(k,8,4)) for k,g in enumerate(gs))
 src.append(gs)
for i in range(n):assert src[re[i]]==src[i][::-1] and src[phm[i]]==src[i]
N=n*K;assert N==560560
diag=[[((8*d+r*D//4-E-8*D)*D)-(z*500001000000*d if r==M else 0) for r in ranks] for d in ds]
# correct units: 8d must in ticks.
diag=[[((8*d*D+r*D//4-E-8*D)*D)-(z*500001000000*d if r==M else 0) for r in ranks] for d in ds]
dum('geometry.json',dict(n=n,K=K,N=N,directed=sum(map(len,adj)),source=src,electronicWords=W2,electronicReflection=re.tolist(),electronicPH=phm.tolist(),occ=occ))
# symmetric normalized sparse operator, no eigensolve except tiny knots
base=sp.kron(sp.csr_matrix(Kmat),sp.eye(K,format='csr'),format='csr')
core=base+sp.diags(np.asarray(diag,dtype=np.float64).ravel()/S,format='csr')
for j in range(4):
 a=np.array([k for k in range(K) if up[k][j]>=0]);b=np.array([up[k][j] for k in a]);val=-np.sqrt(np.array([occ[k][j]+1 for k in a]))
 o=sp.coo_matrix((np.r_[val,val],(np.r_[a,b],np.r_[b,a])),shape=(K,K)).tocsr()
 core+=sp.kron(sp.diags(np.array(src)[:,j]/F),o,format='csr')
core.sort_indices();assert (core-core.T).nnz==0
guard()
# deterministic fixed CG, stop if curvature nonpositive, only final proposal.
rhs=np.ones(N);x=np.zeros(N);r=rhs.copy();p=r.copy();rr=float(r@r);rr0=rr;receipt=[]
for it in range(1,65):
 if rr==0:break
 Ap=core@p;cur=float(p@Ap)
 if not math.isfinite(cur) or cur<=0:stop('cg_nonpositive_curvature',step=it,curvature=cur,history=receipt)
 alpha=rr/cur;x+=alpha*p;r-=alpha*Ap;rrnew=float(r@r);rel=math.sqrt(rrnew/rr0)
 receipt.append(dict(step=it,curvature=cur,residual=rel))
 if not math.isfinite(rel):stop('cg_nonfinite',step=it,history=receipt)
 if rel<=1e-10:break
 p=r+(rrnew/rr)*p;rr=rrnew
 guard()
dum('cg.json',dict(steps=len(receipt),history=receipt,nnz=core.nnz))
print('cg steps',len(receipt),'last',receipt[-1],flush=True)
# orbit average and canonical quantization, q shape and positivity checked
R=(re[:,None]*K+rot[None,:]).ravel();H=(phm[:,None]*K+np.arange(K)[None,:]).ravel();roots=np.minimum.reduce([np.arange(N),R,H,R[H]])
v=(x+x[R]+x[H]+x[R[H]])/4;v=v[roots];v*=1000*np.tile(np.sqrt(wt),n)
if not np.isfinite(v).all() or (v<.5).any() or v.max()>=2**31-.5:stop('proposal_positive_int32',min=float(v.min()),max=float(v.max()))
q=np.floor(v+.5).astype('<i4');assert np.array_equal(q[R],q) and np.array_equal(q[H],q)
(P/'q-original.i32le.bin').write_bytes(q.tobytes());dum('QORIGINAL.json',dict(sha=sha(q.tobytes()),qmin=int(q.min()),qmax=int(q.max())))
# BigInt row generation and exact bank
srcraw=[[g*10**18 for g in gs] for gs in src]
def row(i,k):
 j=i*K+k;d={j:diag[i][k]}
 def add(a,b):d[a]=d.get(a,0)+b
 for e in adj[i]:add(e*K+k,-S)
 for h in range(4):
  g=srcraw[i][h]
  if not g:continue
  if up[k][h]>=0:add(i*K+up[k][h],-g)
  if dn[k][h]>=0:add(i*K+dn[k][h],-g*occ[k][h])
 return d
def evaluate(q,name):
 q=list(map(int,q));bad=[];raw=bytearray(N*16);mn=None;arg=None;minrep=None
 for i in range(n):
  off=i*K
  for k in range(K):
   j=off+k;v=diag[i][k]*q[j]-sum(S*q[e*K+k] for e in adj[i])
   for h,g in enumerate(srcraw[i]):
    if g:
     if up[k][h]>=0:v-=g*q[off+up[k][h]]
     if dn[k][h]>=0:v-=g*occ[k][h]*q[off+dn[k][h]]
   if v<=0:bad.append(j)
   if mn is None or v<mn:mn=v;arg=j
   raw[16*j:16*j+16]=v.to_bytes(16,'little',signed=True)
  if i%25==0:guard()
 (P/f'{name}-rows.i128le.bin').write_bytes(raw);dum(f'{name}-summary.json',dict(N=N,bad=bad,minimum=str(mn),arg=arg,sha=sha(raw)))
 return raw,bad,mn,arg
def readrow(raw,i):return int.from_bytes(raw[16*i:16*i+16],'little',signed=True)
raw,J,mn,arg=evaluate(q,'old');print('exact old bad',len(J),'min',mn,flush=True)
if not J:
 dum('result.json',dict(status='PASS',mode='direct_no_local_repair',target=E,rows=N,minimum=str(mn),arg=arg,qSHA=sha(q.tobytes()),rowsSHA=sha(raw),elapsed=time.monotonic()-t0));raise SystemExit(0)
if len(J)>64:stop('too_many_deficient_rows',bad=len(J))
js=set(J);assert all(int(R[j]) in js and int(H[j]) in js for j in J)
mat=[];affected=set();qint=list(map(int,q));T=[]
for j in J:
 d=row(j//K,j%K);assert sum(v*qint[k] for k,v in d.items())==readrow(raw,j)
 for k,v in d.items():
  if k!=j:
   assert v<=0
   if v:
    affected.add(k);assert v*wt[k%K]==row(k//K,k%K).get(j,0)*wt[j%K]
 diagj=d[j];off=sum(abs(d.get(k,0)) for k in J if k!=j)
 if diagj<=0 or diagj<=off:stop('local_DD_failure',j=j,diag=str(diagj),off=str(off))
 T.append(max(0,S+off-readrow(raw,j)));mat.append([d.get(k,0) for k in J])
dum('localized.json',dict(J=J,A=[[str(v) for v in r] for r in mat],rhs=[str(x) for x in T],outside=sorted(affected-js)))
# one exact rational Gaussian solve
m=len(J);a=[[Fraction(v) for v in r]+[Fraction(t)] for r,t in zip(mat,T)]
for i in range(m):
 assert a[i][i]!=0
 for j in range(i+1,m):
  if a[j][i]:
   f=a[j][i]/a[i][i];a[j]=[v-f*w for v,w in zip(a[j],a[i])]
delta=[Fraction(0)]*m
for i in range(m-1,-1,-1):delta[i]=(a[i][-1]-sum(a[i][j]*delta[j] for j in range(i+1,m)))/a[i][i]
assert all(x>=0 for x in delta)
for i,j in enumerate(J):
 assert sum(v*x for v,x in zip(mat[i],delta))==T[i] and delta[i]==delta[J.index(int(R[j]))]==delta[J.index(int(H[j]))]
inc=[ceil(t.numerator,t.denominator) for t in delta]
dum('delta.json',dict(delta=[str(x) for x in delta],inc=inc))
if max(inc)>4096:stop('ceil_cap',maxInc=max(inc))
qnew=q.copy()
for j,i in zip(J,inc):
 if int(q[j])+i>=2**31:stop('int32_cap',row=j)
 qnew[j]+=i
assert np.array_equal(qnew[R],qnew) and np.array_equal(qnew[H],qnew)
losses=[];newint=list(map(int,qnew))
for j in sorted(affected-js):
 d=row(j//K,j%K);o=readrow(raw,j);v=sum(w*newint[k] for k,w in d.items())
 assert sum(w*qint[k] for k,w in d.items())==o and o>=v
 losses.append(dict(i=j,old=str(o),new=str(v),loss=str(o-v)))
dum('outside-losses.json',losses)
if any(int(v['new'])<=0 for v in losses):stop('outside_guard',bad=sum(int(v['new'])<=0 for v in losses),min=min(int(v['new']) for v in losses))
for j in J:assert sum(w*newint[k] for k,w in row(j//K,j%K).items())>=S
(P/'q-new.i32le.bin').write_bytes(qnew.tobytes());dum('QFREEZE.json',dict(J=J,inc=inc,sha=sha(qnew.tobytes())))
newraw,bad,mn,arg=evaluate(qnew,'new')
assert all(readrow(raw,j)==readrow(newraw,j) for j in range(N) if j not in js and j not in affected)
dum('result.json',dict(status='NONWIN' if bad else 'PASS',mode='localized_repair',target=E,rows=N,oldBad=len(J),newBad=len(bad),maxInc=max(inc),minimum=str(mn),arg=arg,qSHA=sha(qnew.tobytes()),rowsSHA=sha(newraw),elapsed=time.monotonic()-t0))
