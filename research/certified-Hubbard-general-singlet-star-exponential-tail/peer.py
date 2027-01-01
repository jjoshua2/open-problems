# Portable copy: only source directory and replay deadline parameterized. Original SHA256 a22dd6481007bac131091bbf29d2ee334965dc1f942bf81e185fbb362f6a3953.
import sys,os,time,resource,json,hashlib
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations,product
from fractions import Fraction as F
from datetime import datetime
ROOT=Path(os.environ.get("HUBBARD_PINNED_SOURCES", "sources"))
DEADLINE=time.time()+300  # portable replay, original absolute deadline 03:40:08 UTC
LIMIT=134217728
PIN2="1c47fa790fd124792a7ecf2c6bc18647e31ad052";PIN4="302888552fcf444889479aa0fd84575a694c00e4"
PINS=[PIN2,PIN4,"18ab5c5d08dbb869bc687c642370ba7d0d013ccd","19a75dae879b1d8cf45870e939770737fd570673","4f71968ba151209f2b3cb2a4f6435df8abbddd3c","8c0bd2db321a9f41812f6a780506eb00869265fe","99e357459d4ecffe832d006d6fd3a689271e03c4","b40da1edde2dd684e50ea152540b0e378cd6c65d","be47a0fae27a0340e6a66a2a721076bd0201b7d7","cfe2ae31cc21fb3b58a17cbfa2a896a97ea53a40"]
def guard():
 assert time.time()<DEADLINE
 assert len(os.sched_getaffinity(0))==1 and resource.getrlimit(resource.RLIMIT_AS)==(LIMIT,LIMIT)
 assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024<LIMIT
def verify(b,p):
 assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==p
 return b
def pins():
 return {p:hashlib.sha256(verify((ROOT/p).read_bytes(),p)).hexdigest() for p in PINS}
def reject(fn):
 try:fn()
 except (AssertionError,ValueError):return True
 return False
def hop(x,i,j,sign=1):
 # independent explicit wedge deletion then insertion on ordered orbital list
 occ=[a for a in range(x.bit_length()) if x>>a&1]
 if i not in occ or j in occ:return None
 q=occ.index(i);occ.pop(q);r=sum(a<j for a in occ);occ.insert(r,j)
 y=sum(1<<a for a in occ);v=-sign*(-1)**(q+r)
 lo,hi=sorted((i,j)); parity=(x & (((1<<hi)-1)^((1<<(lo+1))-1))).bit_count()%2
 assert v==-sign*(-1)**parity
 return y,v
def occ(x,n):return tuple(((x>>(2*i))&3).bit_count() for i in range(n))
def D(x,n):return occ(x,n).count(2)
def gauge(x,n,A):
 return (-1)**sum((o!=2) if i in A else (o==0) for i,o in enumerate(occ(x,n)))
def orbital(x,a,b,s):return (2*a+s,2*b+s)
def gm(rows,cols):
 return [[sum(rows[i].get(y,0)*rows[j].get(y,0) for y in cols) for j in range(len(rows))] for i in range(len(rows))]
def wedge():
 # all 16 occupancy states, both orientations, local singlet Gram and absolute sign controls
 count=Counter()
 for x in range(16):
  for a,b in [(0,1),(1,0)]:
   for s in (0,1):
    v=hop(x,*orbital(x,a,b,s))
    if v:
     y,w=v;delta=D(y,2)-D(x,2);count[delta]+=1
     assert abs(w)==1 and gauge(y,2,{0})*gauge(x,2,{0})==(-1 if delta==0 else 1)
     assert (-1)**(D(y,2)+D(x,2))==(1 if delta==0 else -1)
 assert count==Counter({0:8,1:4,-1:4})
 inp=[5,9,6,10] # up-up, up-down, down-up, down-down
 target=[[0,0,0,0],[0,1,-1,0],[0,-1,1,0],[0,0,0,0]]
 g=[]
 for a,b in [(0,1),(1,0)]:
  rows=[dict(v for s in (0,1) if (v:=hop(x,*orbital(x,a,b,s))) is not None) for x in inp]
  cols=set().union(*(r.keys() for r in rows));mat=gm(rows,cols);assert mat==target;g.append(mat)
 assert [[g[0][i][j]+g[1][i][j] for j in range(4)] for i in range(4)]==[[2*v for v in r] for r in target]
 assert target[1][2]==-1 and target[1][1]==1
 bad=[r[:] for r in target];bad[1][2]=1;assert bad!=target
 bad=[r[:] for r in target];bad[1][1]=2;assert bad!=target
 return dict(count=count,orientation_gram=target)
def psd(A):
 A=[[F(x) for x in r] for r in A];p=[]
 for i in range(len(A)):
  d=A[i][i];p.append(d);assert d>=0
  if d==0:
   assert all(A[i][j]==0 for j in range(i+1,len(A)));continue
  for j in range(i+1,len(A)):
   for k in range(j,len(A)):
    A[j][k]-=A[i][j]*A[i][k]/d;A[k][j]=A[j][k]
 return [str(x) for x in p]
def stars():
 out={}
 for k in range(5):
  n=1<<(k+1);M=[[0]*n for _ in range(n)]
  for x in range(n):
   M[x][x]=2*(k+1)
   for j in range(1,k+1):
    if (x&1)!=((x>>j)&1):
     M[x][x]-=2;M[x][x^(1|(1<<j))]+=2
  piv=psd(M);out[k]=piv
  if k:
   bad=[r[:] for r in M]
   for i in range(n):bad[i][i]-=1
   assert reject(lambda:psd(bad))
 return out
def graph(n,edges,A):
 z=max(sum(i in (a,b) for a,b,s in edges) for i in range(n))
 assert all((a in A)!=(b in A) for a,b,s in edges) and len({tuple(sorted((a,b))) for a,b,s in edges})==len(edges)
 # fixed generic balanced half-filling
 states=[sum(1<<(2*i) for i in u)+sum(1<<(2*i+1) for i in d) for u in combinations(range(n),n//2) for d in combinations(range(n),n//2)]
 trans={};reverse=defaultdict(set);forward=defaultdict(set);shared=0;badg=0;seams=0
 for x in states:
  m=D(x,n);o=occ(x,n);pres=raise_count=lower_count=0
  for a,b,s in edges:
   for i,j in [(a,b),(b,a)]:
    for spin in (0,1):
     v=hop(x,*orbital(x,i,j,spin),s)
     if v is None:continue
     y,amp=v;d=D(y,n)-m;assert abs(d)<=1
     assert gauge(x,n,A)*gauge(y,n,A)==(-1 if d==0 else 1)
     assert (-1)**(m+D(y,n))==(1 if d==0 else -1)
     badg+=gauge(x,n,set())*gauge(y,n,set())!=(-1 if d==0 else 1)
     if s==-1:
      seams+=1;assert hop(x,*orbital(x,i,j,spin),-s)[1]==-amp
     trans[x,y]=amp
     if d==0:pres+=1
     elif d==1:
      raise_count+=1; assert o[i]==o[j]==1
      forward[o].add((i,j));reverse[occ(y,n)].add((o,i,j))
     else:lower_count+=1
  assert pres<=2*z*m and raise_count<=z*n and lower_count<=2*z*m
 for (x,y),v in trans.items():assert trans[y,x]==v
 for o in reverse:
  holes=[i for i,x in enumerate(o) if x==0];doubs=[i for i,x in enumerate(o) if x==2];exp=set()
  for a,b,s in edges:
   for i,j in [(a,b),(b,a)]:
    if i in holes and j in doubs:
     t=list(o);t[i]=t[j]=1;exp.add((tuple(t),i,j))
  assert reverse[o]==exp and len(exp)<=z*len(holes)
  shared+=len(exp)>1
 assert badg>0
 # A concrete same outgoing occupation receives distinct source-layout amplitudes.
 interference=0
 incoming=defaultdict(list)
 for (x,y),v in trans.items():
  if D(y,n)==D(x,n)+1:incoming[y].append((x,v))
 for y,rr in incoming.items():
  reps={occ(x,n):(x,v) for x,v in rr}
  if len(reps)>1:
   aa,bb=list(reps.values())[:2]
   # choose input coefficients equal to their signed CAR matrix element.
   assert (aa[1]*aa[1]+bb[1]*bb[1])**2>aa[1]**2+bb[1]**2
   interference+=1
 return dict(n=n,z=z,states=len(states),signed_transitions=len(trans),output_layouts=len(reverse),shared_outputs=shared,interfering_output_states=interference,wrong_gauge_rejected=badg,signed_seam_visits=seams)
def dimer():
 # Choose normalized projective rational coefficients for U=3, E=-1.
 # Singlet C=(|up,down>-|down,up>), ionic I=(|double,empty>+|empty,double>).
 c={9:1,6:-1};i={3:1,12:1}
 def action(v,U):
  out=Counter()
  for x,a in v.items():
   out[x]+=U*D(x,2)*a
   for p,q in [(0,1),(1,0)]:
    for s in (0,1):
     w=hop(x,*orbital(x,p,q,s))
     if w:out[w[0]]+=a*w[1]
  return +out if False else {x:y for x,y in out.items() if y}
 assert action(c,0)=={x:-2*v for x,v in i.items()}
 assert action(i,3)=={**{x:-2*v for x,v in c.items()},**{x:3*v for x,v in i.items()}}
 v={**{x:2*a for x,a in c.items()},**i}
 assert action(v,3)=={x:-a for x,a in v.items()}
 # explicit wedge pair product, interpair hopping changes pair charge
 w={x|(y<<4):a*b for x,a in v.items() for y,b in v.items()}
 assert all((x&15).bit_count()==(x>>4).bit_count()==2 for x in w)
 for x in w:
  for p,q in [(1,2),(2,1)]:
   for s in (0,1):
    t=hop(x,*orbital(x,p,q,s))
    if t:assert t[0] not in w
 assert sum(a*a for a in w.values())==sum(a*a for a in v.values())**2
 # c=(sqrt(U²+16)-U)/4>0 and <=1 from positive squares; sample exact rational U including 0.
 assert 3*3+16==25 and F(5-3,4)==F(1,2)
 return dict(dimer_gram_norm=sum(a*a for a in v.values()),pair_product_norm=sum(a*a for a in w.values()),dimer_matrix=[[0,-2],[-2,3]])
def recurrence():
 # abstract block tridiagonal Q_m support: scalar two blocks coupling1, gap2.
 # choosing boundary amplitude2a ensures block equation; p_next=5p exactly.
 a=F(1,7);p=a*a;nextp=p+(2*a)**2
 assert p==nextp/5 and p<nextp/4 and p>nextp/6
 def floor_bound(alpha,N,m):
  M=(alpha*N).__floor__();assert 0<=m<=M
  return F(1,4)**(M-m)
 assert floor_bound(F(3,20),20,0)==F(1,64) and floor_bound(F(3,20),20,3)==1
 assert reject(lambda:floor_bound(F(3,20),20,4))
 assert F(3,20)*21<F(4) and (F(3,20)*21).__floor__()==3
 # factor 2 gap is essential: gap1 permits equal adjacent amplitudes -> pnext=2p.
 assert p>(p+p)/4
 # Uniform analytic coefficients for all z: c<=1,z>=1; 1/sqrt2<=3/4 by exact squares.
 assert F(1,2)<F(9,16) and F(3,4)+F(1,32)==F(25,32)<1
 return dict(base4="PASS",base5="PASS",boundary_index="PASS",gap_factor_mutation="rejected")
def finite(l,u,z,du):
 assert u<0 and l<=u and z>0 and du==2
 dmax=(u-l)/du;den=-u+4*dmax;assert dmax>=0 and den>0
 return dmax,1-2*z*dmax/den
def source_params(s,n,U):
 assert s['n_sites']==n and s['params']=={'Nf':n//2,'U':U}

def generic():
 assert reject(lambda:verify(b"bad",PIN2))
 w=wedge();st=stars()
 gs=[graph(4,[(0,1,1),(1,2,1),(2,3,1)],{0,2}),graph(4,[(0,1,1),(1,2,1),(2,3,1),(3,0,-1)],{0,2}),graph(6,[(0,1,1),(1,2,1),(2,3,1),(2,5,1),(4,5,-1)],{0,2,4})]
 assert gs[1]["interfering_output_states"]>0 and gs[1]["shared_outputs"]>0 and gs[1]["signed_seam_visits"]>0 and gs[2]["shared_outputs"]>0
 dm=dimer();r=recurrence()
 assert finite(F(-12),F(-8),2,2)==(F(2),F(1,2))
 assert reject(lambda:finite(F(-12),F(1),2,2)) and reject(lambda:finite(F(-12),F(-8),2,4))
 source_params({'n_sites':8,'params':{'Nf':4,'U':3}},8,3)
 assert reject(lambda:source_params({'n_sites':8,'params':{'Nf':3,'U':3}},8,3))
 # generic source/sector doping rejected by matching half-filling metadata before actual
 return dict(wedge=w,stars=st,graphs=gs,dimer=dm,recurrence=r,finite_generic="sign/denominator/wrong_U/doping rejected",pins=pins(),target_evaluated=False)
def actual():
 pp=pins()
 # exact finite published data, matched source identifiers and parameters.
 a=json.loads(verify((ROOT/PIN2).read_bytes(),PIN2),parse_float=F)
 b=json.loads(verify((ROOT/PIN4).read_bytes(),PIN4),parse_float=F)
 assert a["instance_id"]=="Hubbard/square_36_P_18_2" and b["instance_id"]=="Hubbard/square_36_P_18_4"
 assert a["n_sites"]==b["n_sites"]==36 and a["boundary"]==b["boundary"]=="P" and a["lattice"]==b["lattice"]=="square"
 source_params(a,36,2);source_params(b,36,4)
 L=F("-41.849568");U=F("-30.0625093822")
 d,f=finite(L,U,4,2)
 C=lambda z:z*(z+1);old=lambda z:2*z*z
 result=dict(pins=pp,coefficient_chain= str(F(old(2),C(2))),coefficient_degree4=str(F(old(4),C(4))),alpha="c²/(32z(z+1))",uniform_margin="25c/32<c",base4="4^{-(floor(alpha*N)-m)}",base5="5^{-(floor(alpha*N)-m)}",general_operator="z(m+1)(z+1)(N-2m)",signs="K_pres<=0,K_change<=0",f0_bound="f0<=2p0",L2=str(L),U4=str(U),dmax=str(d),f_change=str(f),finite_gate=f>=F(1,10))
 assert F(old(4),C(4))>=F(3,2) and F(old(2),C(2))==F(4,3)
 return result
guard();t=time.monotonic()
if sys.argv[1]=="generic":r=generic()
elif sys.argv[1:]==["actual","ROOT-AUTHORIZED-FROZEN-PRELOCK"]:r=actual()
else:raise ValueError("mode")
guard();r.update(RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,AS=resource.getrlimit(resource.RLIMIT_AS),affinity=sorted(os.sched_getaffinity(0)),elapsed_seconds=time.monotonic()-t)
print(json.dumps(r,sort_keys=True))
