from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
import json,hashlib
src=Path('source.json').read_bytes();j=json.loads(src)
assert j['instance_id']=='Hubbard/square_36_P_18_4' and j['n_sites']==36 and j['boundary']=='P' and j['params']==dict(Nf=18,U=4)
assert hashlib.sha1(b'blob '+str(len(src)).encode()+b'\0'+src).hexdigest()=='302888552fcf444889479aa0fd84575a694c00e4'
assert '−30.0625093822t' in Path('prior/RESULT.md').read_text()
U=F('-30.0625093822')
site=lambda x,y:(x%6)+6*(y%6)
edge=lambda a,b:tuple(sorted((a,b)))
e={edge(site(x,y),site(x+1,y)) for x in range(6) for y in range(6)}|{edge(site(x,y),site(x,y+1)) for x in range(6) for y in range(6)}
assert len(e)==72 and all(a!=b for a,b in e)
adj=[sorted(b if a==i else a for a,b in e if i in (a,b)) for i in range(36)]
assert all(len(a)==4 and len(set(a))==4 for a in adj)
assert Counter(edge(i,j) for i,row in enumerate(adj) for j in row)==Counter({k:2 for k in e})
seams=[(a,b) for a,b in e if (abs(a-b)==5 and a//6==b//6) or abs(a-b)==30];assert len(seams)==12
Path('graph.json').write_text(json.dumps(dict(bonds=sorted(e),stars=adj,seams=sorted(seams)),indent=2)+'\n')
# Literal local ordered Fock CAR, site-major i-up,i-down,j-up,j-down, coefficient -1.
def hop(m,a,b):
 assert (m>>a&1) and not(m>>b&1)
 s=-(-1)**sum((m>>j)&1 for j in range(a))
 z=m^(1<<a);s*=(-1)**sum((z>>j)&1 for j in range(b))
 return z^(1<<b),s
P=[5,9,6,10] # spin basis ↑↑,↑↓,↓↑,↓↓
Q=[3,12] # one doubly occupied site and one hole
B=[[0 for _ in P] for _ in Q]
PP=[[0 for _ in P] for _ in P]
for j,m in enumerate(P):
 for a,b in [(0,2),(2,0),(1,3),(3,1)]:
  if (m>>a&1) and not(m>>b&1):
   t,s=hop(m,a,b)
   if t in Q:B[Q.index(t)][j]+=s
   else:PP[P.index(t)][j]+=s
assert all(v==0 for row in PP for v in row)
G=[[sum(B[k][i]*B[k][j] for k in range(2)) for j in range(4)] for i in range(4)]
assert G==[[0,0,0,0],[0,2,-2,0],[0,-2,2,0],[0,0,0,0]]
# Check local site-major <-> external spin-major gauge on every physical bond and local 2-electron word.
# Under any occupied spectator subset, local-first wedge permutation sign proof is parity of inversions;
# for even hop a->b the spectator annihilation and creation parity contributions cancel in local-first.
# Explicit local mapping of the four spin orbitals under every full global bond position.
embedding_checks=0
for a,b in e:
 order=[a,a+36,b,b+36]
 for m in P:
  occ=[order[k] for k in range(4) if m>>k&1];g=(-1)**sum(x>y for i,x in enumerate(occ) for y in occ[i+1:])
  full=sum(1<<i for i in occ)
  for u,v in [(0,2),(2,0),(1,3),(3,1)]:
   if m>>u&1 and not m>>v&1:
    z,s=hop(m,u,v);dest=[order[k] for k in range(4) if z>>k&1]
    gd=(-1)**sum(x>y for i,x in enumerate(dest) for y in dest[i+1:])
    out,sg=hop(full,order[u],order[v]);assert out==sum(1<<i for i in dest) and sg==g*s*gd
    embedding_checks+=1
# Star proof via exact rational elimination of 2*(5/2 I-sum singlet) = I+sum swap.
# 5 spins, center bit0; swap bit0 with each of bits1..4.
M=[[int(i==j) for j in range(32)] for i in range(32)]
for m in range(32):
 for j in range(1,5):
  n=m^((1<<0)|(1<<j)) if (m&1)!=((m>>j)&1) else m
  M[n][m]+=1
assert M==[list(row) for row in zip(*M)]
A=[[F(x) for x in row] for row in M];pivots=[]
for k in range(32):
 d=A[k][k];assert d>=0;pivots.append(d)
 if not d:
  assert all(A[k][j]==A[j][k]==0 for j in range(k+1,32))
 else:
  for i in range(k+1,32):
   for j in range(k+1,32):A[i][j]-=A[i][k]*A[k][j]/d
# Exact rational elimination proves star PSD; reconstruct independent angular momentum identity in report.
Cstar=4*F(36,2)*F(5,2);Cbond=4*len(e);assert Cstar==180 and Cbond==288
pstar=Cstar/(U*U+Cstar);pctrl=F(Cbond)/(U*U+Cbond)
out=dict(source_sha256=hashlib.sha256(src).hexdigest(),source_git_blob=hashlib.sha1(b'blob '+str(len(src)).encode()+b'\0'+src).hexdigest(),sites=36,bonds=len(e),seams=len(seams),degree=4,bond_star_multiplicity=2,local_P=P,local_Q=Q,local_PP=PP,local_T_QP=B,local_TtT=G,local_embedding_checks=embedding_checks,star_operator_integer=M,star_exact_pivots=list(map(str,pivots)),star_rank=sum(p!=0 for p in pivots),Cstar=str(Cstar),Cbond=Cbond,U=str(U),p_no_doublon_upper=str(pstar),p_at_least_one_doublon_lower=str(1-pstar),control_p0_upper=str(pctrl),improvement=str(pctrl-pstar),primary=pstar<=F(1,6),secondary=pctrl-pstar>=F(1,20))
Path('result.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k!='star_operator_integer'},indent=2))
