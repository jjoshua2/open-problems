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
# Exact mask rank and diagonal trace trial data, plus Gershgorin pointwise hole mask upper r(w).
# Original audited local positive-vector spin bounds are recomputed exactly, no optimizer.
GE={};out=[]
for r in json.load(open('source_receipts.json')):
 f=Path('official')/r['file'];assert subprocess.check_output(['git','hash-object',str(f)],text=True).strip()==r['pin']==r['current'];d=json.loads(f.read_text(),parse_float=F)
 N,E,H,P,C,g=graph(d);p=d['params'];h=N-p['N_up']-p['N_dn'];J=F(p['J'])
 assert N in(16,26)and h in(2,4)and len(E)==len(H)and all(x==10 for x in H.values())and p['N_up']==p['N_dn']
 key=(N,h)
 if key not in GE:
  B=[sum(1<<i for i in s)for s in combinations(range(N),h)];arr=np.array(B,np.uint64)
  assert len(B)==math.comb(N,h)
  t=[star_bound(N,E,h,arr),point_square(P,arr)]
  for a in(180,420,600):
   z,den,nt=double_star(N,E,arr,a);t.append((z,den))
  common=math.lcm(*(den for z,den in t));v=np.full(len(B),2**62,np.int64)
  for z,den in t:
   assert common%den==0 and int(z.max())*(common//den)<2**62
   v=np.minimum(v,z*(common//den))
  S=[F(int(x),common)for x in v];A=np.zeros(len(B),np.int64);occ=np.zeros(len(B),np.int64);cut=np.zeros(len(B),np.int64)
  for i,j in E:
   x=(np.right_shift(arr,np.uint64(i))&1).astype(np.int64);y=(np.right_shift(arr,np.uint64(j))&1).astype(np.int64)
   A+=x*y;occ+=(1-x)*(1-y);cut+=x^y
  assert np.all(A+occ+cut==len(E))and A.min()==0 and A.max()==(1 if h==2 else 4)
  if N==26:assert np.all(cut==4*h-2*A)and np.all(occ==len(E)-4*h+A)
  event=A==1 if h==2 else A>=3
  # independent graph traversal checks four-hole event exactly equals connected induced graph.
  adj={i:set()for i in range(N)}
  for i,j in E:adj[i].add(j);adj[j].add(i)
  for k,s in enumerate(combinations(range(N),h)):
   V=set(s);Q=[s[0]];C={s[0]}
   while Q:
    i=Q.pop()
    for j in adj[i]&V:
     if j not in C:C.add(j);Q.append(j)
   assert (len(C)==h)==bool(event[k])
  GE[key]=B,S,A,occ,cut,event
 else:B,S,A,occ,cut,event=GE[key]
 Nup=p['N_up'];Ndn=p['N_dn'];ne=N-h;spin_dim=math.comb(ne,Nup);D=len(B)*spin_dim
 ecount=int(event.sum())
 assert 0<ecount<len(B)
 if h==2:assert ecount==len(E)
 P0=F(ecount,len(B));dE=ecount*spin_dim;dC=(len(B)-ecount)*spin_dim
 assert dE+dC==D and F(dE,D)==P0
 Ediag=[-J*F(int(k)*Nup*Ndn,ne*(ne-1))for k in occ]
 Emean=sum(Ediag,F(0))/len(B)
 assert Emean==-J*F(len(E)*Nup*Ndn,N*(N-1))
 # r(w)=degree_abs_HCB + J S(w), exact q=ones. Upper round total energy to 0.01.
 # 2 vi vj <= vi²+vj² proves H>=-Σ r(w) Pi_w as form even for coherent states.
 up=[F(-((-(F(int(k))+J*s).numerator*100)//(F(int(k))+J*s).denominator),100)for k,s in zip(cut,S)]
 assert all(v>=F(int(k))+J*s for k,s,v in zip(cut,S,up))
 histE=Counter(v for v,b in zip(up,event)if b);histC=Counter(v for v,b in zip(up,event)if not b)
 Hdiag=Counter(Ediag)
 row=dict(instance=d['instance_id'],source_sha=r['pin'],N=N,h=h,J=str(J),N_up=Nup,N_down=Ndn,
          masks=len(B),spin_dim=spin_dim,dim=D,event_masks=ecount,event_rank=dE,other_rank=dC,p0=str(P0),uniform_energy_total=str(Emean),
          event='NN adjacency h2'if h==2 else 'all four holes connected',
          adjacency_counts={str(k):v for k,v in sorted(Counter(int(x)for x in A).items())},
          diagonal_trial_hist={str(k):v for k,v in sorted(Hdiag.items())},
          reference_event_hist={str(k):v for k,v in sorted(histE.items())},
          reference_other_hist={str(k):v for k,v in sorted(histC.items())})
 out.append(row);print(row['instance'],'event rank',dE,'/',D,'p0',float(P0),'E_unif',float(Emean),'reference bins',len(histE),len(histC),flush=True)
assert len(out)==7 and w==frozen
R=dict(source_pin='8f93cdc52874c5da118c520485f6ce9b5d2eda16',local_spin_witness_parent='430e57a1c7148f23b280472e2f433f47f8f73223',rows=out)
p=Path('histograms.json')
if '--verify'in sys.argv:assert json.loads(p.read_text())==R
else:p.write_text(json.dumps(R,indent=2)+'\n')
print('PASS exact event ranks, independent connected-subgraph traversal, uniform trace, diagonal trial and rounded pointwise reference histograms; all audited local q reverified',flush=True)
