"""Exact split kinetic/exchange bound on 33 actual geometries, with complete-mask or exact count relaxation.
Floating proposals only; integer positive-vector replay and Fraction endpoints."""
from geometry import graph,QH,QS
import numpy as np,json,sys,gzip,math,subprocess,csv
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations,product
from collections import Counter
from scipy.sparse import coo_matrix
if not __debug__:raise RuntimeError('assertions required')
DEN=10**7;QD=1200;LIMIT=50000
frozen=json.loads(gzip.decompress(Path('spin_witness.json.gz').read_bytes()))
w={};cache={}
def cb(A,key):
 key=str(key)
 assert A.dtype==np.int64 and A.shape[0]>0 and (A-A.T).nnz==0 and np.min(A.data,initial=0)>=0
 if key in cache:return cache[key]
 row=np.asarray(A.sum(axis=1)).ravel();assert int(row.max())>=0
 if frozen is None:
  x=np.ones(A.shape[0]);m=int(row.max())
  if m:
   for _ in range(300):
    x=A@x+x;x/=x.max();x=np.maximum(x,1e-11)
  q=np.maximum(1,np.rint(x*10**10)).astype(np.int64)
 else:q=np.array(frozen[key],dtype=np.int64)
 assert len(q)==A.shape[0] and int(q.min())>0 and int(q.max())*int(row.max())<2**63
 y=A@q;assert int(y.min())>=0
 r=max(F(int(a),int(b))for a,b in zip(y,q))
 upper=-((-r.numerator*DEN)//r.denominator)
 assert F(upper,DEN)>=r
 w[key]=[int(k)for k in q];cache[key]=upper
 return upper
def mat(rows,cols,vals,n):
 return coo_matrix((np.array(vals,dtype=np.int64),(np.array(rows,dtype=np.int64),np.array(cols,dtype=np.int64))),shape=(n,n)).tocsr()
def hop_matrix(sites,E,h):
 basis=[sum(1<<i for i in x)for x in combinations(sites,h)];ii={m:k for k,m in enumerate(basis)}
 E=[(1<<i,1<<j,v)for i,j,v in E if i in sites and j in sites]
 rr=[];cc=[];vv=[]
 for k,m in enumerate(basis):
  for a,b,v in E:
   if bool(m&a)!=bool(m&b):rr.append(ii[m^(a|b)]);cc.append(k);vv.append(v)
 return mat(rr,cc,vv,len(basis))
def spin_matrix(sites,E):
 # 2 P_ij after local sublattice pi rotation; exact bipartite check.
 E=[(i,j,v)for i,j,v in E if i in sites and j in sites]
 adj={i:set()for i in sites}
 for i,j,v in E:assert v>=0;adj[i].add(j);adj[j].add(i)
 color={}
 for i in sites:
  if i in color:continue
  color[i]=0;Q=[i]
  while Q:
   a=Q.pop()
   for b in adj[a]:
    if b in color:assert color[a]!=color[b]
    else:color[b]=1-color[a];Q.append(b)
 basis=[sum(1<<i for i in x)for x in combinations(sites,(len(sites)+1)//2)];ii={m:k for k,m in enumerate(basis)}
 rr=[];cc=[];vv=[]
 for k,m in enumerate(basis):
  for i,j,v in E:
   if ((m>>i)^(m>>j))&1:rr.extend([k,ii[m^((1<<i)|(1<<j))]]);cc.extend([k,k]);vv.extend([v,v])
 return mat(rr,cc,vv,len(basis))
# Square patch canonical fixed order; absent sites counted in local projection mask but NOT global holes.
SQE=[(i,j,54 if 4 in(i,j)else 3)for i,j in combinations(range(9),2)if sum(abs(a-b)for a,b in zip(divmod(i,3),divmod(j,3)))==1]
SQH=[(i,j,1)for i,j,v in SQE]
def sq_spin(m):
 sites=tuple(i for i in range(9)if not m>>i&1)
 return cb(spin_matrix(sites,SQE),('sqP',m))
def sq_hop(valid,h):
 sites=tuple(i for i in range(9)if valid>>i&1)
 return cb(hop_matrix(sites,SQH,h),('sqK',valid,h))
def masks_for(arr,S,full=0):
 m=np.full(len(arr),full,dtype=np.int64)
 for k,i in enumerate(S):
  if i is not None:m+=(np.right_shift(arr,np.uint64(i))&np.uint64(1)).astype(np.int64)*(1<<k)
 return m
def max_count_dp(groups,nh):
 # groups contain arrays of upper values (fixed denominator) per possible local h.
 best=[None]*(nh+1);best[0]=0
 for v,count in groups:
  for _ in range(count):
   nxt=[None]*(nh+1)
   for a,x in enumerate(best):
    if x is None:continue
    for b,y in enumerate(v):
     if a+b>nh:break
     z=x+y
     if nxt[a+b] is None or z>nxt[a+b]:nxt[a+b]=z
   best=nxt
 assert best[nh]is not None
 return best[nh]
def square_bounds(P,h,N,arr):
 # For exact full-mask evaluation, invoke local bounds at encountered patterns.
 if arr is not None:
  S=np.zeros(len(arr),np.int64)
  for p in P:
   outside=sum(1<<i for i,s in enumerate(p)if s is None)
   m=masks_for(arr,p,outside);v=np.zeros(512,np.int64)
   for x in np.unique(m):v[x]=sq_spin(int(x))
   assert int(v.max())*len(P)<2**63;S+=v[m]
  spin=F(int(S.max()),DEN*2*QS*6*N)
 else:
  # Exact integer DP on hole counts of actual clipped regions; sum local counts=9h.
  valid=Counter(sum(1<<i for i,s in enumerate(p)if s is not None)for p in P)
  G=[]
  for v,count in valid.items():
   n=v.bit_count();z=[0]*(n+1);S=[i for i in range(9)if v>>i&1];outside=511^v
   for k in range(n+1):
    z[k]=max(sq_spin(outside|sum(1<<i for i in s))for s in combinations(S,k))
   G.append((z,count))
  spin=F(max_count_dp(G,9*h),DEN*2*QS*6*N)
 # Local independent HCB upper at each occupancy count on clipped patches, same exact DP.
 valid=Counter(sum(1<<i for i,s in enumerate(p)if s is not None)for p in P)
 G=[([sq_hop(v,k)for k in range(v.bit_count()+1)],c)for v,c in valid.items()]
 HCB=F(max_count_dp(G,9*h),DEN*6*N)
 return spin,HCB
def double_star(N,E,arr,alpha):
 # Explicit weight per edge centered patch, exact reciprocal adjacent-patch counts.
 adj={i:set()for i in range(N)}
 for i,j in E:adj[i].add(j);adj[j].add(i)
 own={};side={}
 for i,j in E:
  m=len(adj[i])+len(adj[j])-2
  if m==0:own[i,j]=QD;side[i,j]=0
  else:
   own[i,j]=alpha
   assert (QD-alpha)%m==0
   side[i,j]=(QD-alpha)//m
 cov=Counter();tot=np.zeros(len(arr),np.int64);nt=set()
 for i,j in sorted(E):
  L=sorted((side[tuple(sorted((i,k)))],k)for k in adj[i]if k!=j)
  R=sorted((side[tuple(sorted((j,k)))],k)for k in adj[j]if k!=i)
  v=own[i,j]
  if tuple(x for x,k in L)>tuple(x for x,k in R):i,j,L,R=j,i,R,L
  S=(i,j,*[k for x,k in L],*[k for x,k in R]);assert len(set(S))==len(S)
  W=[(0,1,v)]+[(0,k+2,x)for k,(x,_)in enumerate(L)]+[(1,k+2+len(L),x)for k,(x,_)in enumerate(R)]
  for a,b,x in W:cov[tuple(sorted((S[a],S[b])))]+=x
  key=tuple(W);nt.add(key);m=masks_for(arr,S);z=np.zeros(1<<len(S),np.int64)
  for k in np.unique(m):
   k=int(k);z[k]=cb(spin_matrix(tuple(a for a in range(len(S))if not k>>a&1),W),('doubleP',key,k))
  assert int(z.max())*len(E)<2**63;tot+=z[m]
 assert cov==Counter({e:QD for e in E})
 return tot,DEN*2*QD,len(nt)
def star_bound(N,E,h,arr):
 adj={i:set()for i in range(N)}
 for i,j in E:adj[i].add(j);adj[j].add(i)
 if arr is None:
  # Relax occupied degrees to full degrees and place electrons on largest degree sites.
  return F(sum(sorted((len(a)+1 if a else 0 for a in adj.values()),reverse=True)[:N-h]),4*N)
 z=np.zeros(len(arr),np.int64)
 for i in range(N):
  occ=1-(np.right_shift(arr,np.uint64(i))&1).astype(np.int64)
  deg=sum(1-(np.right_shift(arr,np.uint64(j))&1).astype(np.int64)for j in adj[i])
  z+=occ*(deg+(deg>0))
 return z,4
# All target hole masks are explicitly enumerated (maximum 35,960). For each mask,
# keep the pointwise min of several exact P upper certificates. Couple that diagonal
# upper to the HCB majorant before its exact Perron bound.
def point_square(P,arr):
 S=np.zeros(len(arr),np.int64)
 for p in P:
  outside=sum(1<<i for i,s in enumerate(p)if s is None)
  m=masks_for(arr,p,outside);v=np.zeros(512,np.int64)
  for x in np.unique(m):v[x]=sq_spin(int(x))
  assert int(v.max())*len(P)<2**63;S+=v[m]
 return S,DEN*2*QS*6
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
# A_h = number of distinct unordered NN hole-hole bonds; optional C=1[A>=3] for h4.
# H(J)-lambda O lower via joint HCB+J*pointwise Pmax+lambda O.
# Signed lambda allowed (Metzler diagonal shift gives exact row quotient upper).
def choose(A,P,O,J,U,sgn):
 D=np.array([float(J*p)for p in P]);of=np.array(O,dtype=float)
 Afloat=A.astype(float)/QH
 grid=[F(x,4)for x in (1,2,3,4,6,8,12,16,24,32,48,64,96,128,192,256,384,512)]
 best=None; allz=[]
 v=np.ones(len(P))
 for a in grid:
  lam=a*sgn;M=Afloat+diags(D+float(lam)*of)
  z,vv=eigsh(M,k=1,which='LA',tol=3e-10,ncv=30,v0=v,maxiter=5000);v=np.abs(vv[:,0])
  # lambda>0 upper O <= (U+Z)/lambda; lambda<0 lower O >= (U+Z)/lambda.
  b=(float(U)+float(z[0]))/float(lam)
  allz.append([str(lam),float(z[0]),b])
  if best is None or (b*sgn<best[0]*sgn):
   best=(b,lam,v.copy(),float(z[0]))
 return best,allz
def eval_exact(A,P,O,J,lam,q):
 assert q.dtype==np.int64 and len(q)==len(P) and int(q.min())>0
 assert int(np.max(np.asarray(A.sum(axis=1))))*int(q.max())<2**63
 m=A@q
 b=max(F(int(a),QH*int(v))+J*p+lam*int(o)for a,v,p,o in zip(m,q,P,O))
 z=F(-((-b.numerator*10**8)//b.denominator),10**8)
 assert z>=b
 return z
def exact_candidate(A,P,O,J,lam,v,z):
 v=np.abs(v);v=v/v.max();best=None;bestq=None
 # Eigsh proposal plus positive floor. Optional positivity-preserving shifted power
 # iteration used only for improving candidate q; exact row inequality is acceptance.
 d=np.array([float(J*p+lam*int(o))for p,o in zip(P,O)])
 Af=A.astype(float)/QH;shift=max(1.,1.-float(d.min()))
 for minv in (1e-12,1e-10,1e-8):
  u=np.maximum(v,minv)
  for steps in (0,200,500):
   for _ in range(steps):
    u=Af@u+(d+shift)*u;u/=u.max();u=np.maximum(u,minv)
   q=np.maximum(1,np.rint(u*10**12)).astype(np.int64)
   b=eval_exact(A,P,O,J,lam,q)
   if best is None or b<best:best=b;bestq=q.copy()
   if float(best)-z<1e-5:break
  if float(best)-z<1e-5:break
 return best,bestq
# Exact additional positive tilts on SAME audited local geometry, chosen only from
# prior frozen numerical scan. Extra lambda candidates for thermal entropy cap.
# No new trial state, no change to exact prior ground-state conclusions.
extras={
 'tJ/square_16_O_h2_J0.4':[8,12,16,48],
 'tJ/square_26_P_h2_J0.3':[16,24,32,96,8,6],
 'tJ/square_26_P_h2_J0.4':[24,32,48,12],
 'tJ/square_26_P_h2_J0.5':[24,32,64,128,12,8],
 'tJ/square_26_P_h4_J0.3':[16,24],
 'tJ/square_26_P_h4_J0.4':[16,24,64],
 'tJ/square_26_P_h4_J0.5':[16,32]}
verify='--verify'in sys.argv
tf=Path('extra_tilt_witness.json.gz');tw=json.loads(gzip.decompress(tf.read_bytes()))if verify else None
prev=json.load(open('tilted_ground_certified.json'));res=[];wit={};GE={}
for r in json.load(open('source_receipts.json')):
 f=Path('official')/r['file'];assert subprocess.check_output(['git','hash-object',str(f)],text=True).strip()==r['pin']==r['current']
 d=json.loads(f.read_text(),parse_float=F);N,E,H,P,C,g=graph(d);h=N-d['params']['N_up']-d['params']['N_dn'];J=F(d['params']['J']);name=d['instance_id']
 assert len(E)==len(H)and name in extras
 key=(N,h)
 if key not in GE:
  B=[sum(1<<i for i in s)for s in combinations(range(N),h)];arr=np.array(B,np.uint64)
  A=hop_matrix(tuple(range(N)),[(i,j,a)for (i,j),a in H.items()],h)
  t=[star_bound(N,E,h,arr),point_square(P,arr)]
  for alpha in (180,420,600):
   z,den,nt=double_star(N,E,arr,alpha);t.append((z,den))
  common=math.lcm(*(den for z,den in t));v=np.full(len(B),2**62,np.int64)
  for z,den in t:
   assert common%den==0 and int(z.max())*(common//den)<2**62
   v=np.minimum(v,z*(common//den))
  S=[F(int(x),common)for x in v];O=np.zeros(len(B),np.int64)
  for i,j in E:O+=((np.right_shift(arr,np.uint64(i))&1)*(np.right_shift(arr,np.uint64(j))&1)).astype(np.int64)
  obs=O if h==2 else (O>=3).astype(np.int64)
  assert int(obs.min())==0 and int(obs.max())==1
  GE[key]=(A,S,obs)
 else:A,S,obs=GE[key]
 ob='NN_hole_pairs'if h==2 else 'indicator_at_least_3_NN_pairs'
 old=next(z for z in prev if z['instance']==name and z['observable']==ob and z['direction']=='upper')
 U=F(old['trial_total_upper'])
 D=np.array([float(J*p)for p in S]);Af=A.astype(float)/QH;starts=np.ones(len(S))
 for k0 in sorted(extras[name]):
  la=F(k0);k=str((name,str(la)))
  if verify:q=np.array(tw[k],np.int64);b=eval_exact(A,S,obs,J,la,q)
  else:
   M=Af+diags(D+float(la)*obs);z,v=eigsh(M,k=1,which='LA',tol=3e-10,ncv=30,v0=starts,maxiter=7000);starts=np.abs(v[:,0])
   b,q=exact_candidate(A,S,obs,J,la,starts,float(z[0]))
  wit[k]=[int(v)for v in q]
  res.append(dict(instance=name,observable=ob,lambda_exact=str(la),tilted_total_lower=str(-b),source_sha=r['pin'],trial_total_upper=str(U),ground_ratio=str((U+b)/la)))
  print('exact extra positive tilt',name,str(la),'Z',str(b),'ground ratio',float((U+b)/la),flush=True)
assert w==frozen and len(res)==sum(map(len,extras.values()))
if verify:
 assert wit==tw and res==json.load(open('extra_tilt_certified.json'))
else:
 tf.write_bytes(gzip.compress(json.dumps(wit,separators=(',',':')).encode(),mtime=0));Path('extra_tilt_certified.json').write_text(json.dumps(res,indent=2)+'\n')
print('PASS',len(res),'exact additional positive tilts and same audited spin-mask witnesses',flush=True)
