import time,resource,hashlib,json,itertools as it,math,subprocess
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
t0=time.monotonic(); A=Path('../hh_reflection_rational_author');D=Path('../hh_o8_m3_design')
S=10**12;F=10**9;E=Q('-10.605674015784');theta=Q(500001,1000000)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(A/'SHA256SUMS')=='2964a16f507fb2e28b77d59e5562849800d49537179702ffc6abc382a2b28a2c'
raw=json.loads((D/'source.json').read_text())['source']['raw'].encode();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='e42abdcb54ce5d181de605346083d15165b73c1d'
source=json.loads(raw);assert source['params']=={'t':1,'U':8,'w':.25,'g':.5,'spinless':False,'N_up':4,'N_dn':4} and source['boundary']=='O'
# Independently literal 16-bit ordered wedge CAR, same native q wire ordering.
masks=[u for u in range(256) if u.bit_count()==4];words=[u|(v<<8) for u in masks for v in masks];idx={m:i for i,m in enumerate(words)}
def hop(m,a,b):
 if not m>>b&1 or m>>a&1:return None
 n=m^(1<<b);s=(-1)**((m&((1<<b)-1)).bit_count()+(n&((1<<a)-1)).bit_count())
 return n^(1<<a),-s
adj=[];dbl=[];g=[]
for m in words:
 u=m&255;d=m>>8;D0=(u&d).bit_count();dbl.append(D0)
 a=[]
 for k in [0,8]:
  for j in range(k,k+7):
   for r,s in ((j,j+1),(j+1,j)):
    x=hop(m,r,s)
    if x:
     n,c=x;assert c==-1;a.append(idx[n])
 adj.append(sorted(a))
 rho=[(u>>j&1)+(d>>j&1)-1 for j in range(8)]
 assert sum(rho)==0 and sum(x*x for x in rho)==2*D0
 # Orthogonal pair reflection plus/minus coordinates, uniform even projection zero as sum rho=0.
 gg=[]
 for sg in (1,-1):
  x=Q(sum((rho[j]+sg*rho[7-j])**2 for j in range(4)),8)
  n=x*F*F;assert n.denominator==1;n=n.numerator
  a0=math.isqrt(n);rr=a0+(a0*a0<n);assert (rr==0 if n==0 else (rr-1)**2<n<=rr**2)
  gg.append(rr)
 assert Q(sum(i*i for i in gg),F*F)<=theta*D0
 if D0==0:assert gg==[0,0]
 g.append(gg)
assert len(words)==4900 and sum(map(len,adj))==39200
assert all(len(a)==len(set(a)) and all(i in adj[j] for j in a) for i,a in enumerate(adj))
basis=json.load(open(A/'basis.json'));ct=[(p,r) for p in range(10) for r in range(10-p)];ci={x:i for i,x in enumerate(ct)}
assert basis['words']==words and basis['D']==dbl and [sorted(a) for a in basis['adj']]==adj and basis['g_ticks']==g and basis['counts']==[list(x) for x in ct]
assert basis['target_ticks']==E*S and len(ct)==basis['K']==55
# Exact prior knot witnesses bind literal Git archives and recompute all positive rows.
K={}
for u in (0,2,4,5,6,7,8):
 fname=f'knot{u}.json';b=(A/fname).read_bytes()
 pins=dict((Path(path).name,h) for h,path in (x.split() for x in Path('../hh_reflection_rational_peer/parent-pins.sha256').read_text().splitlines()))
 assert hashlib.sha256(b).hexdigest()==pins[fname]
 assert (Path('../hh_reflection_localrepair_author')/fname).read_bytes()==b
 q=list(map(int,json.loads(b)['q']));assert len(q)==4900 and min(q)>0
 vals=[Q(u*dbl[i]*q[i]-sum(q[j] for j in adj[i]),q[i]) for i in range(4900)]
 K[u]=Q(min(vals)*S//1,S)
print('knots exact',K,flush=True)
expected=[-9517540966288,-6225634144683,-4235806999379,-3593490652487,-3103863038099,-2723099919327,-2420831432203]
assert [K[u]*S for u in K]==expected
# Rational infinite barrier and exact directed reserves.
s=K[6]-K[5];eps=-E-8+K[6]+Q(1,2)+(2-4*theta)*s;Ac=theta*s
assert 0<s<Q(1,2) and eps>Q(1808977685,S) and Ac<Q(251,1000)
assert Q(101,20)>Q(1,2)+Q(4,102) and 5*(2+Q(16,102))<11 and 4-11*Q(251,1000)==Q(1239,1000)
def down(x):return Q(x*S//1,S)
def up(x):return Q(-((-x*S)//1),S)
def lam(u):
 if u<=0:return K[0]+4*u
 ks=list(K)
 for a,b in zip(ks,ks[1:]):
  if u<=b:return down((K[a]*(b-u)+K[b]*(u-a))/(b-a))
 return K[8]
def barrier(r):return Q(r,4)-Q(1,2)-Q(4,r+1)
d=down(barrier(100));tails=[]
for r in range(99,9,-1):
 z=up(Q(r+1)/d);u=8-up(theta*z);d=Q(r,4)-E-8+lam(u);assert d>0
 tails.append([r,int(z*S),int(u*S),int(d*S)])
z=up(Q(10)/d);zt=int(z*S)
outtail={'knots':{str(u):int(v*S) for u,v in K.items()},'epsilon':str(eps),'A':str(Ac),'d100':str(barrier(100)),'d100_floor':int(down(barrier(100))*S),'pivots':tails,'z9':zt}
Path('independent-tail.json').write_text(json.dumps(outtail,indent=2))
# Sole frozen q and raw proposal rounding, no numerical solver.
assert sha(A/'q.bin')=='17dd60a3b11a90de19ccac8fccfb37d6a939830e80e05d3149ab3535a795809d'
assert sha(A/'raw.npy')=='e7521cc9597fd6a6a20e99f235c746184e661a2a36ff622b2fe32f610689fb1e'
q=np.fromfile(A/'q.bin',dtype='<i8').tolist();raw=np.load(A/'raw.npy',allow_pickle=False)
assert len(q)==raw.size==269500 and min(q)>0 and max(q)==2**50 and np.isfinite(raw).all() and np.all(raw>0)
mx=Q.from_float(float(raw.max()))
for x,a in zip(raw,q):
 y=Q.from_float(float(x))*2**50/mx
 assert (y+Q(1,2))//1==a
# Independent full physical comparator row scatter: arbitrary integers, diag then electronic and phonon offdiagonal contributions.
h=[0]*len(q);K0=len(ct);Et=int(E*S)
for i in range(4900):
 for k,(p,r) in enumerate(ct):
  x=i*K0+k;diag=(8*dbl[i]*S+(p+r)*S//4-Et-8*S)*S
  if p+r==9:diag-=zt*500001000000*dbl[i]
  h[x]=diag*q[x]
for i in range(4900):
 for j in adj[i]:
  for k in range(K0):h[j*K0+k]-=S*S*q[i*K0+k]
 for k,(p,r) in enumerate(ct):
  if p+r==9:continue
  for a,c in enumerate((p,r)):
   nxt=(p+1,r) if a==0 else (p,r+1);l=ci[nxt]
   x=i*K0+k;y=i*K0+l;gg=(S*S//F)*g[i][a]
   h[y]-=gg*(c+1)*q[x];h[x]-=gg*q[y]
mn=min(h);mi=h.index(mn);bad=sum(v<=0 for v in h)

# Independently validated old exact row bank and fixed diagnostic J.
oldrow=Path('../hh_reflection_rational_author/rows.txt')
assert [int(x) for x in oldrow.read_text().splitlines()]==h
J=[45,46,49,269490,269491,269494];assert [i for i,v in enumerate(h) if v<=0]==J
assert sha(oldrow)=='038bbd715213e461b5434001a53c78daba7038ea0232325bcc935237269e7b0a'
Anew=Path('../hh_reflection_localrepair_author')
assert sha(Anew/'SHA256SUMS')=='b974b7d192630936a2ab33d8153d6d14b071dc9892be7bc43398bafd5af6862a'
K0=len(ct)
def coeff_row(x):
 i,k=divmod(x,K0);p,r=ct[k];rank=p+r
 diag=(8*dbl[i]*S+rank*S//4-Et-8*S)*S-(zt*500001000000*dbl[i] if rank==9 else 0)
 out={x:diag}
 for j in adj[i]:out[j*K0+k]=-S*S
 for a,c in enumerate((p,r)):
  up=(p+1,r) if a==0 else (p,r+1);dn=(p-1,r) if a==0 else (p,r-1)
  gg=(S*S//F)*g[i][a]
  if gg:
   if up in ci:out[i*K0+ci[up]]=-gg
   if c:out[i*K0+ci[dn]]=-gg*c
 return out
B=[coeff_row(x) for x in J]
assert all(sum(v*q[k] for k,v in b.items())==h[x] for x,b in zip(J,B))
# Support is symmetric under positive factors; inspect both orientations of all touched neighbors.
outside=sorted(set().union(*(set(b) for b in B))-set(J));assert len(outside)==16
B0=[[b.get(j,0) for j in J] for b in B]
assert all(B0[i][i]>=36*S*S and sum(-x for j,x in enumerate(b) if j!=i)<2*S*S and sum(b)>=32*S*S for i,b in enumerate(B0))
assert min(h[x] for x in J)>-228*S*S
Nconn={x:{j:coeff_row(x).get(j,0) for j in J if coeff_row(x).get(j,0)} for x in outside}
assert all(len(v)==1 for v in Nconn.values()) and min(h[x] for x in outside)>1171*S*S and max(-a for v in Nconn.values() for a in v.values())<3*S*S
assert [(i,j) for i in range(6) for j in range(i+1,6) if B0[i][j]]==[(0,1),(3,4)]
# Exact generic rational Gaussian elimination (not author pair formulas).
rhs=[-h[x]+100*S*S for x in J];M=[list(map(Q,b))+[Q(v)] for b,v in zip(B0,rhs)]
for i in range(6):
 p=M[i][i];assert p>0;M[i]=[x/p for x in M[i]]
 for j in range(6):
  if i==j:continue
  v=M[j][i];M[j]=[a-v*b for a,b in zip(M[j],M[i])]
delta=[r[-1] for r in M]
assert all(0<x<=Q(328,32) for x in delta)
assert [sum(x*y for x,y in zip(b,delta)) for b in B0]==rhs
inc=[-((-x)//1) for x in delta];assert all(1<=i<=11 for i in inc)
q2=q[:]
for x,i in zip(J,inc):q2[x]+=i
np.array(q2,dtype='<i8').tofile('independent-q.bin')
# Candidate hash and raw bytes only, no author score.
assert sha(Path('independent-q.bin'))==sha(Anew/'q.bin')
# Independent exact full corrected scatter and compare local update formula.
h2=[0]*len(q2)
for i in range(4900):
 for k,(p,r) in enumerate(ct):
  x=i*K0+k;diag=(8*dbl[i]*S+(p+r)*S//4-Et-8*S)*S-(zt*500001000000*dbl[i] if p+r==9 else 0);h2[x]=diag*q2[x]
for i in range(4900):
 for j in adj[i]:
  for k in range(K0):h2[j*K0+k]-=S*S*q2[i*K0+k]
 for k,(p,r) in enumerate(ct):
  if p+r==9:continue
  for a,c in enumerate((p,r)):
   nxt=(p+1,r) if a==0 else (p,r+1);l=ci[nxt];x=i*K0+k;y=i*K0+l;gg=(S*S//F)*g[i][a]
   h2[y]-=gg*(c+1)*q2[x];h2[x]-=gg*q2[y]
touch=set(J)|set(outside)
for i,(a,b) in enumerate(zip(h,h2)):
 if i not in touch:assert a==b
 else:assert b-a==sum(coeff_row(i).get(j,0)*v for j,v in zip(J,inc))
mn=min(h2);bad=sum(x<=0 for x in h2)
Path('independent-rows.txt').write_text('\n'.join(map(str,h2))+'\n')
out={'J':J,'BJJ':B0,'rhs':rhs,'delta':[str(x) for x in delta],'inc':inc,'outside':outside,'outside_min_original':str(min(h[x] for x in outside)),'outside_max_coupling':str(max(-a for v in Nconn.values() for a in v.values())),'J_original_rows':[h[x] for x in J],'J_corrected_rows':[h2[x] for x in J],'rows':len(h2),'bad':bad,'minval':str(mn),'minindex':h2.index(mn),'target':str(E),'q_hash':sha(Path('independent-q.bin')),'rows_hash':sha(Path('independent-rows.txt'))}
Path('independent.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2));print('elapsed',time.monotonic()-t0,'peak',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
