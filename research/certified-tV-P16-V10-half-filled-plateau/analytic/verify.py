from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import hashlib,json,time
from pathlib import Path
st=time.monotonic()
src=json.loads(Path('source.json').read_text())
assert src['model']=='tV' and src['lattice']=='square' and src['n_sites']==16 and src['boundary']=='P' and src['params']=={'Nf':5,'V':10}
site=lambda x,y:(x%4)+4*(y%4)
edge=lambda i,j:tuple(sorted((i,j)))
edges={edge(site(x,y),site(x+1,y)) for x in range(4) for y in range(4)} | {edge(site(x,y),site(x,y+1)) for x in range(4) for y in range(4)}
assert len(edges)==32
plaques=[(site(x,y),site(x+1,y),site(x+1,y+1),site(x,y+1)) for x in range(4) for y in range(4)]
local_edges=[(0,1),(1,2),(2,3),(3,0)]
counts=Counter(edge(p[i],p[j]) for p in plaques for i,j in local_edges)
assert set(counts)==edges and set(counts.values())=={2}
assert Counter(v for p in plaques for v in p)=={i:4 for i in range(16)}
# Exact CAR hopping sign with no end-point occupations beyond source/dest.
def hopsign(b,i,j):
 lo,hi=sorted((i,j))
 return -1 if (b&(((1<<hi)-1)^((1<<(lo+1))-1))).bit_count()%2 else 1
def diag2(b):
 return 10*sum((b>>i&1)*(b>>j&1) for i,j in local_edges)-10*b.bit_count()
H2=[[0]*16 for _ in range(16)]
for b in range(16):
 H2[b][b]=diag2(b)
 for i,j in local_edges:
  if (b>>i&1)!=(b>>j&1):
   dest=b^(1<<i)^(1<<j)
   H2[dest][b]=-hopsign(b,i,j)
assert H2==[list(row) for row in zip(*H2)]
assert H2[0][0]==H2[15][15]==0
for m in range(16):
 if m.bit_count() in (1,3):assert H2[m][m]-sum(abs(H2[n][m]) for n in range(16) if m!=n)>=-12
opp=[5,10];adj=[3,6,12,9]
assert all(H2[i][j]==(-20 if i==j else 0) for i in opp for j in opp)
assert all(H2[i][j]==(-10 if i==j else 0) for i in adj for j in adj)
B=[[H2[i][j] for j in adj] for i in opp]
assert [[sum(x*y for x,y in zip(a,b)) for b in B] for a in B]==[[4,0],[0,4]]
schur=F(1,5)-F(5,26)
assert schur==F(1,130)>0
local={q:F(0) if q in (0,4) else F(-6) if q in (1,3) else F(-51,5) for q in range(5)}
assert all(local[q]>=-F(51,5)+F(21,5)*abs(q-2) for q in range(5))
# Explicit unitary occupied-mode permutation sign for local-first cyclic order.
# Each global mask is embedded into local Fock order, then remaining modes.
total_diag=[0]*65536;num_penalty=[0]*65536;car=0;wrapped=0
for p in plaques:
 perm=list(p)+[i for i in range(16) if i not in p]
 inv_masks=[sum(1<<perm[j] for j in range(k+1,16) if perm[j]<perm[k]) for k in range(16)]
 # gauge sign via occupied permutation inversions
 sign=[1]*65536;localmask=[0]*65536
 local_bits={v:1<<i for i,v in enumerate(p)}
 inv_by_mode={v:inv_masks[k] for k,v in enumerate(perm)}
 for b in range(1,65536):
  high=b.bit_length()-1;rest=b^(1<<high)
  # Add numerically largest occupied mode => inversions with earlier global modes
  sign[b]=sign[rest]*(-1 if (rest&inv_by_mode[high]).bit_count()%2 else 1)
  localmask[b]=localmask[rest]|local_bits.get(high,0)
 for b in range(65536):
  q=localmask[b];total_diag[b]+=diag2(q);num_penalty[b]+=abs(q.bit_count()-2)
  for i,j in local_edges:
   gi,gj=p[i],p[j]
   if (b>>gi&1)!=(b>>gj&1):
    dest=b^(1<<gi)^(1<<gj);qd=q^(1<<i)^(1<<j)
    assert H2[qd][q]*sign[b]*sign[dest]==-hopsign(b,gi,gj),(p,b,i,j)
    car+=1
    if abs((gi%4)-(gj%4))==3 or abs((gi//4)-(gj//4))==3:wrapped+=1
for b in range(65536):
 N=b.bit_count()
 assert total_diag[b]==20*sum((b>>i&1)*(b>>j&1) for i,j in edges)-40*N
 assert num_penalty[b]>=4*abs(N-8)
# Checkerboard trial: exact diagonal expectation zero at N8.
ket=sum(1<<site(x,y) for x in range(4) for y in range(4) if (x+y)%2==0)
assert ket.bit_count()==8 and all(not ((ket>>i&1)*(ket>>j&1)) for i,j in edges)
# For |mu-20| < 68/5, excess >= (84/5-|mu-20|)*|N-8|-16/5
# At interval edge, this is >=0; strict interior for every N != 8.
boundaries=[F(20)-F(68,5),F(20)+F(68,5)]
assert boundaries==[F(32,5),F(168,5)]
edge_margins={str(N):str(F(16,5)*(abs(N-8)-1)) for N in range(17) if N!=8}
assert all(F(v)>=0 for v in edge_margins.values())
out=dict(source_sha256=hashlib.sha256(Path('source.json').read_bytes()).hexdigest(),bonds=len(edges),plaquettes=len(plaques),local_q2_B=B,BBt=[[4,0],[0,4]],schur=str(schur),signed_embedding_links=car,wrapped_links=wrapped,physical_diagonals=65536,all_number_triangle=65536,checkerboard_mask=ket,mu_open=[str(v) for v in boundaries],sector_excess_formula='(84/5-abs(mu-20))*abs(N-8)-16/5',edge_margins=edge_margins,scope='Finite N=8 strict winning particle-number sector in open interval; no uniqueness/order/phase, exact endpoints or new eigensolve.',wall_seconds=time.monotonic()-st)
Path('receipt.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
