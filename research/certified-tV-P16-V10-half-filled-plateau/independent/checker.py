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
# Any full N-sector: sum q_p=4N, triangle inequality sum |q_p-2|>=4|N-8|.
# h sum equals H-20N (each bond twice, site 4 times); diagonal checkerboard N8 gives exact zero H expectation.
chess=sum(1<<site(x,y) for x in range(4) for y in range(4) if (x+y)%2==0);assert chess.bit_count()==8
assert all(not(chess>>a&1 and chess>>b&1) for a,b in bonds)
# Difference to checkerboard grand energy -8mu bounded below by -16/5+(84/5)*|N-8|+(20-mu)(N-8)
# At endpoints 32/5 and 168/5 differences >=0; for open interval every nonzero d gives strictly positive slope interior.
a,b=F(32,5),F(168,5)
bounds={}
for N in range(17):
 if N==8:continue
 d=N-8
 f=lambda mu:F(-16,5)+F(84,5)*abs(d)+(20-mu)*d
 assert f(a)>=0 and f(b)>=0 and f((a+b)/2)>0
 bounds[N]=[str(f(a)),str(f(b))]
out=dict(source_sha256=hashlib.sha256(src).hexdigest(),source_git_blob=hashlib.sha1(b'blob '+str(len(src)).encode()+b'\0'+src).hexdigest(),plaquettes=len(pl),bonds=len(bonds),bond_multiplicity=2,site_multiplicity=4,local_q2_B=B,BBt=BB,schur=str(schur),local_lower=list(map(str,lower)),embedded_car_checks=checks,checkerboard=chess,open_mu_interval=[str(a),str(b)],other_particle_number_endpoint_margins=bounds)
Path('exact-receipt.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
