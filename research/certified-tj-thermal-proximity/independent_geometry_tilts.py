from itertools import combinations,product
from collections import Counter
from functools import cache
from pathlib import Path
from fractions import Fraction as F
import json,gzip,math,ast,numpy as np
P=Path('qmbl_tj_thermal_proximity')
if not P.exists():P=Path('.')
spin=json.loads(gzip.decompress((P/'spin_witness.json.gz').read_bytes()))

used=set()
def geometry(N):
 if N==26:
  # Exact quotient r=x−5y; original frozen index ordering sorted (5r mod26,−r mod26).
  rr=sorted(range(26),key=lambda r:((5*r)%26,(-r)%26));ix={r:i for i,r in enumerate(rr)}
  assert len(ix)==26 and (5-5*1)%26==(-1-5*5)%26==0
  E={tuple(sorted((ix[r],ix[(r+d)%26])))for r in range(26)for d in (1,5)}
  # 3x3 patch local slot row major (x,y): r offset a−5b, one anchor per quotient class.
  patches=[tuple(ix[(r+a-5*b)%26]for a,b in product(range(3),repeat=2))for r in rr]
  assert len(E)==52 and all((rr[i]-rr[j])%2 for i,j in E)
 else:
  xy=list(product(range(4),repeat=2));ix={p:i for i,p in enumerate(xy)}
  E={(i,j)for i,j in combinations(range(16),2)if sum(abs(a-b)for a,b in zip(xy[i],xy[j]))==1}
  patches=[tuple(ix.get((x+a,y+b))for a,b in product(range(3),repeat=2))for x,y in product(range(-2,4),repeat=2)]
  assert len(E)==24
 # Exact local center-weight edge cover.
 cover=Counter()
 for p in patches:
  u=[j for j in p if j is not None];assert len(u)==len(set(u))
  for i,j in combinations(range(9),2):
   if p[i] is not None and p[j] is not None and sum(abs(a-b)for a,b in zip(divmod(i,3),divmod(j,3)))==1:
    cover[tuple(sorted((p[i],p[j])))]+=54 if 4 in (i,j)else 3
 assert cover==Counter({e:120 for e in E})
 return E,patches
@cache
def local_upper(key,mask):
 # Frozen exact positive vector q in documented lexicographic spin-combination order.
 # Independent matrix-free row evaluation of Marshall-gauged 2P.
 if key[0]=='sqP':
  n=9;ls=[(i,j,54 if 4 in (i,j)else 3)for i,j in combinations(range(9),2)if sum(abs(a-b)for a,b in zip(divmod(i,3),divmod(j,3)))==1]
  sk=str(('sqP',mask))
 else:
  ls=key[1];n=1+max(max(i,j)for i,j,v in ls);sk=str(('doubleP',ls,mask))
 occ=tuple(i for i in range(n)if not mask>>i&1)
 # all integer/half-integer spin irreps represented in smallest nonnegative Mz, local SU2 invariant.
 B=[frozenset(c)for c in combinations(occ,(len(occ)+1)//2)];idx={v:i for i,v in enumerate(B)}
 q=spin[sk];used.add(sk);assert len(q)==len(B) and min(q)>0
 ee=[(i,j,v)for i,j,v in ls if i in occ and j in occ]
 # bipartite occupied graph validate.
 col={}
 for i in occ:
  if i in col:continue
  col[i]=0;Q=[i]
  while Q:
   u=Q.pop()
   for a,b,z in ee:
    if u not in (a,b):continue
    v=b if u==a else a
    if v in col:assert col[v]!=col[u]
    else:col[v]=1-col[u];Q.append(v)
 mx=F(0)
 for k,I in enumerate(B):
  num=0
  for i,j,v in ee:
   if (i in I)!=(j in I):num+=v*(q[k]+q[idx[I.symmetric_difference({i,j})]])
  mx=max(mx,F(num,q[k]))
 return math.ceil(mx*10**7)
def patch_values(P,holes,n):
 # Source uses integer bit positions for absent sites and holes.
 m=np.zeros(len(holes),dtype=np.int64)
 for k,j in enumerate(P):
  if j is None:m|=1<<k
  else:m|=((holes>>j)&1)*(1<<k)
 return m
def eval_table(key,pattern,holes,n):
 m=patch_values(pattern,holes,n);D={int(k):local_upper(key,int(k))for k in np.unique(m)}
 return np.array([D[int(k)]for k in m],np.int64)
def geometry_masks(N,h):
 E,P0=geometry(N);B=[sum(1<<i for i in c)for c in combinations(range(N),h)];arr=np.array(B,dtype=np.int64);idx={m:i for i,m in enumerate(B)}
 assert len(B)==math.comb(N,h)
 adj={i:set()for i in range(N)}
 for i,j in E:adj[i].add(j);adj[j].add(i)
 # star from occupied incident count; zero-degree isolated terms zero.
 star=np.zeros(len(arr),np.int64)
 for i in range(N):
  d=sum(1-((arr>>j)&1)for j in adj[i]);star+=(1-((arr>>i)&1))*(d+(d>0))
 sq=np.zeros(len(arr),dtype=np.int64)
 for p in P0:sq+=eval_table(('sqP',),p,arr,9)
 bounds=[(star,4),(sq,10**7*240)]
 for alpha in (180,420,600):
  totals=np.zeros(len(arr),dtype=np.int64);covered=Counter()
  side={e:(1200-alpha)//(len(adj[e[0]])+len(adj[e[1]])-2)for e in E}
  for e,s in side.items():assert s*(len(adj[e[0]])+len(adj[e[1]])-2)==1200-alpha
  for a,b in sorted(E):
   left=sorted((side[tuple(sorted((a,j)))],j)for j in adj[a]-{b});right=sorted((side[tuple(sorted((b,j)))],j)for j in adj[b]-{a})
   if [v for v,j in left]>[v for v,j in right]:a,b,left,right=b,a,right,left
   pat=(a,b,*[i for v,i in left],*[i for v,i in right]);assert len(set(pat))==len(pat)
   ls=tuple([(0,1,alpha)]+[(0,2+i,v)for i,(v,j)in enumerate(left)]+[(1,2+len(left)+i,v)for i,(v,j)in enumerate(right)])
   for i,j,w in ls:covered[tuple(sorted((pat[i],pat[j])))]+=w
   totals+=eval_table(('doubleP',ls),pat,arr,len(pat))
  assert covered==Counter({e:1200 for e in E})
  bounds.append((totals,2*1200*10**7))
 # actual common exact denominators via Python Fraction, no int overflow.
 S=[min(F(int(x[k]),den)for x,den in bounds)for k in range(len(B))]
 O=[sum(((mask>>i)&1)*((mask>>j)&1)for i,j in E)for mask in B]
 if h==4:
  for mask,o in zip(B,O):
   occ={i for i in range(N)if mask>>i&1};seen={min(occ)};stack=list(seen)
   while stack:
    a=stack.pop()
    for b in (adj[a]&occ)-seen:seen.add(b);stack.append(b)
   assert (len(seen)==4)==(o>=3) and o<=4
 # independently reconstruct hard-core unsigned hole hopping neighbors
 NN=[[idx[m^((1<<i)|(1<<j))]for i,j in E if ((m>>i)^(m>>j))&1]for m in B]
 assert all(len(set(n))==len(n)for n in NN)
 return S,O,NN
# independently recalculate exact event histograms and extra positive tilts.
H=json.load(open(P/'histograms.json'))['rows'];extras=json.load(open(P/'extra_tilt_certified.json'));tw=json.loads(gzip.decompress((P/'extra_tilt_witness.json.gz').read_bytes()))
G={};count=0
for r in H:
 N,h,J=r['N'],r['h'],F(r['J']);up,dn=r['N_up'],r['N_down'];name=r['instance']
 if (N,h)not in G:
  S,O,NN=geometry_masks(N,h);E,_=geometry(N);B=[sum(1<<i for i in z)for z in combinations(range(N),h)]
  occ=[sum(not(m>>i&1)and not(m>>j&1)for i,j in E)for m in B]
  cut=[len(q)for q in NN]
  assert all(a+b+c==len(E)for a,b,c in zip(O,occ,cut))
  event=[o==1 if h==2 else o>=3 for o in O]
  G[N,h]=S,O,NN,E,B,occ,cut,event
 S,O,NN,E,B,occ,cut,event=G[N,h]
 spinD=math.comb(N-h,up);D=len(B)*spinD;e=sum(event)
 assert e*spinD==r['event_rank'] and (len(B)-e)*spinD==r['other_rank'] and D==r['dim'] and F(e,len(B))==F(r['p0'])
 assert Counter(O)==Counter({int(k):v for k,v in r['adjacency_counts'].items()})
 ed=[-J*F(k*up*dn,(N-h)*(N-h-1))for k in occ]
 assert Counter(ed)==Counter({F(k):v for k,v in r['diagonal_trial_hist'].items()})
 assert sum(ed,F(0))/len(B)==F(r['uniform_energy_total'])
 rr=[F(math.ceil((F(d)+J*s)*100),100)for d,s in zip(cut,S)]
 for side,key in [(True,'reference_event_hist'),(False,'reference_other_hist')]:
  assert Counter(x for x,v in zip(rr,event)if v==side)==Counter({F(k):v for k,v in r[key].items()})
 for x in extras:
  if x['instance']!=name:continue
  lam=F(x['lambda_exact']);q=tw[str((name,str(lam)))];assert len(q)==len(B)and min(q)>0
  Z=max(F(sum(q[j]for j in nn),q[i])+J*S[i]+lam*int(event[i])for i,nn in enumerate(NN))
  Zr=F(math.ceil(Z*10**8),10**8)
  assert -Zr==F(x['tilted_total_lower'])
  count+=1
 print('independent mask rank/hist/full extra tilts',name,e,len(B),flush=True)
assert used==set(spin)and count==27
print('all independent 1166 local witnesses, 7 exact hist/ranks and 27 extra tilts PASS')
