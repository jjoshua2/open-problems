from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import json, hashlib,itertools
src=Path('source.json').read_bytes();j=json.loads(src)
assert j['instance_id']=='tV/square_16_P_5_10' and j['params']==dict(Nf=5,V=10) and j['n_sites']==16 and j['boundary']=='P'
site=lambda x,y:(x%4)+4*(y%4)
edge=lambda a,b:tuple(sorted((a,b)))
bonds={edge(site(x,y),site(x+1,y)) for x in range(4) for y in range(4)}|{edge(site(x,y),site(x,y+1)) for x in range(4) for y in range(4)}
assert len(bonds)==32
pl=[(site(x,y),site(x+1,y),site(x+1,y+1),site(x,y+1)) for y in range(4) for x in range(4)]
bc=Counter(edge(p[i],p[(i+1)%4]) for p in pl for i in range(4));sc=Counter(a for p in pl for a in p)
assert set(bc)==bonds and set(bc.values())=={2} and set(sc.values())=={4} and len(sc)==16
def car(m,a,b):
 assert (m>>a&1) and not (m>>b&1)
 # ordered orbital annihilation and creation signs
 t=m^(1<<a)
 return -(-1)**(((m&((1<<a)-1)).bit_count()+(t&((1<<b)-1)).bit_count())%2)
# local Hamiltonian in cyclic plaquette orbital labels, h=1/2 local hop+5 bond occupation-5n, exact doubled integer matrix
matrices={}
for q in range(5):
 ms=[m for m in range(16) if m.bit_count()==q];ix={m:i for i,m in enumerate(ms)};H=[[0]*len(ms) for m in ms]
 for i,m in enumerate(ms):
  H[i][i]=10*sum((m>>a&1)*(m>>((a+1)%4)&1) for a in range(4))-10*q
  for a in range(4):
   for b in ((a+1)%4,(a-1)%4):
    if (m>>a&1) and not (m>>b&1):H[ix[m^(1<<a)^(1<<b)]][i]+=car(m,a,b)
 assert H==[list(x) for x in zip(*H)]
 matrices[q]=(ms,H)
 if q in (0,4):assert H==[[0]]
 if q in (1,3):
  assert all(H[i][i]==-10 and sum(abs(H[i][k]) for k in range(len(ms)) if k!=i)==2 for i in range(len(ms)))
ms,H=matrices[2];opp=[ms.index(5),ms.index(10)];adj=[i for i in range(6) if i not in opp]
assert all(H[i][j]==(-20 if i==j else 0) for i in opp for j in opp)
assert all(H[i][j]==(-10 if i==j else 0) for i in adj for j in adj)
B=[[H[i][j] for j in adj] for i in opp]
BB=[[sum(a*b for a,b in zip(v,w)) for w in B] for v in B];assert BB==[[4,0],[0,4]]
# h+51/5 I lower complement 26/5 I; Schur =1/5 I - (1/4)(5/26) BB^T=1/130 I.
schur=F(1,5)-F(1,4)*F(5,26)*BB[0][0];assert schur==F(1,130)>0
lower=[F(0),F(-6),F(-51,5),F(-6),F(0)]
assert all(lower[q]>=F(-51,5)+F(21,5)*abs(q-2) for q in range(5))
# Full Fock embedding: reorder plaquette cyclic orbitals first then all other sites ascending.
# Gauge on a full determinant is sign of permutation between global and local-first ordered occupied list.
# Exhaust every full mask and legal plaquette move to verify local signs after wedge gauge.
checks=0
for p in pl:
 order=list(p)+[a for a in range(16) if a not in p];pos={a:i for i,a in enumerate(order)}
 # gauge parity via precomputed pairs where new order reverses old global order.
 invbits=[sum(1<<b for b in range(a+1,16) if pos[b]<pos[a]) for a in range(16)]
 gauge=[1]*(1<<16)
 for m in range(1,1<<16):
  low=m&-m;a=low.bit_length()-1;t=m^low;gauge[m]=gauge[t]*(-1)**((t&invbits[a]).bit_count())
 for m in range(1<<16):
  lm=sum(((m>>p[i])&1)<<i for i in range(4))
  for i in range(4):
   for k in ((i+1)%4,(i-1)%4):
    if lm>>i&1 and not lm>>k&1:
     a,b=p[i],p[k];t=m^(1<<a)^(1<<b)
     assert car(m,a,b)==gauge[m]*car(lm,i,k)*gauge[t];checks+=1
assert checks==16*4*2*2**14

# Fixed observable inequality h >= -52/5 + (29/10) P_bad
shift=F(52,5);kap=F(29,10)
assert all(lower[q]>=-shift+kap for q in (0,1,3,4))
schur_obs=shift-10-F(BBt[0][0],4)/(shift-5-kap)
assert shift-5-kap==F(5,2) and schur_obs==0
# Exact N8 census all increasing bit masks
masks=[m for m in range(1<<16) if m.bit_count()==8]
assert len(masks)==12870
c=sum(1<<site(x,y) for x in range(4) for y in range(4) if (x+y)%2==0);c2=c^65535
assert c in masks and c2 in masks
assert all(not(c>>a&1 and c>>b&1) for a,b in bonds)
hist=Counter();good=[];bcmin=None;w=[]
with open('census.tsv','w') as f:
 for m in masks:
  defect=sum(sum((m>>p[i]&1)<<i for i in range(4)) not in (5,10) for p in pl)
  D=(m&c).bit_count()-(m&c2).bit_count()
  hist[defect]+=1
  if defect==0:good.append(m)
  else:
   if bcmin is None or defect<bcmin:bcmin=defect;w=[m]
   elif defect==bcmin:w.append(m)
  f.write(f'{m}\t{defect}\t{D}\n')
assert sorted(good)==sorted([c,c2]) and bcmin>=4
# One fixed signed trial |A>=30|c>-H_hop|c>, no normalization needed
def hop(m):
 d={}
 for a,b in bonds:
  if bool(m>>a&1)==bool(m>>b&1):continue
  if not m>>a&1:a,b=b,a
  t=m^(1<<a)^(1<<b);d[t]=d.get(t,0)+car(m,a,b)
 return d
hc=hop(c)
assert all(m.bit_count()==8 and m!=c and (m&c2).bit_count()==1 and abs(v)==1 for m,v in hc.items())
A={c:30}
for m,r in hc.items():A[m]=-r
assert all(v!=0 for v in A.values())
def pot(m):return 10*sum((m>>a&1)*(m>>b&1) for a,b in bonds)
assert pot(c)==0 and all(pot(m)==30 for m in hc)
assert all(not(set(hop(m))&set(hc)) for m in hc)
x={};actions=0;exterior=0
for m,v in A.items():
 x[m]=x.get(m,0)+pot(m)*v
 for b,s in hop(m).items():
  x[b]=x.get(b,0)+s*v;actions+=1;exterior+=b not in A
N=sum(v*v for v in A.values());H1=sum(v*x[m] for m,v in A.items());H2=sum(v*v for v in x.values())
assert N==900+len(hc) and H1==-30*len(hc)
U=F(H1,N);assert U<0
with open('trial.tsv','w') as f:
 for m in sorted(set(A)|set(x)):f.write(f'{m}\t{A.get(m,0)}\t{x.get(m,0)}\n')
upper_defect=(U+F(32,5))/kap;wlo=1-upper_defect/bcmin;D2=64*wlo
control_defect=F(32,5)/kap;control_w=1-control_defect/bcmin
assert 0<=upper_defect<=16 and 0<=wlo<=1
out=dict(source_sha256=hashlib.sha256(src).hexdigest(),source_git_blob=hashlib.sha1(b'blob '+str(len(src)).encode()+b'\0'+src).hexdigest(),plaquettes=len(pl),bonds=len(bonds),local_q2_B=B,BBt=BB,schur_prior=str(schur),schur_observable=str(schur_obs),local_lower=list(map(str,lower)),embedded_car_checks=checks,shift=str(shift),kappa=str(kap),physical_H_bound_constant=str(F(-32,5)),N8_masks=len(masks),histogram=dict(sorted(hist.items())),checkerboards=sorted(good),b_min=bcmin,min_count=len(w),min_witness=min(w),min_witnesses=w,trial=dict(checkerboard=c,coefficient=30,hop_support=len(hc),support=len(A),action_rows=len(x),directed_actions=actions,exterior_actions=exterior,N=N,H1=H1,H2=H2,U=str(U)),control_U='0',control_defect_upper=str(control_defect),control_weight_lower=str(control_w),defect_upper=str(upper_defect),weight_lower=str(wlo),D2_lower=str(D2),normalized_D2_lower=str(D2/256),primary=wlo>=F(3,5),secondary=wlo>=F(1,2),strict=wlo>control_w)
Path('result.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k!='min_witnesses'},indent=2))
