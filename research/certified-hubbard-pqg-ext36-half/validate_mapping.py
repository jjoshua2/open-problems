"""Independent integer Fock matrix check of the selective particle-hole gauge."""
from itertools import combinations,product
from collections import defaultdict

def words(n,k):
 return [sum(1<<i for i in occ) for occ in combinations(range(n),k)]
def hcol(up,dn,L,M,AP,U):
 V=L*M;out=defaultdict(int);out[up,dn]+=U*(up&dn).bit_count()
 for i in range(V):
  x,y=i%L,i//L
  for dx,dy in [(1,0),(-1,0),(0,1),(0,-1)]:
   j=((x+dx)%L)+L*((y+dy)%M)
   gauge=-1 if AP and dy and not 0<=y+dy<M else 1
   between=((1<<max(i,j))-(1<<(min(i,j)+1)))
   for spin,b in enumerate((up,dn)):
    if b>>j&1 and not b>>i&1:
     phase=(-1)**((b&between).bit_count())
     c=b^(1<<i)^(1<<j)
     key=(c,dn) if spin==0 else (up,c)
     out[key]-=gauge*phase
 return {k:v for k,v in out.items() if v}

def ph(b,L,M):
 V=L*M;phase=(-1)**sum(i+(i%L)+(i//L) for i in range(V) if b>>i&1)
 return b^((1<<V)-1),phase

for L,M in [(4,4),(4,6)]:
 for AP,nu,nd in product((False,True),(1,2),(1,)):
  V=L*M;count=0
  ups=words(V,nu);dns=words(V,nd)
  # Full 4x4 sectors; 4x6 deterministic representative columns.
  if V>16:ups=ups[:20]
  for up,dn in product(ups,dns):
   a=hcol(up,dn,L,M,AP,-8);dnph,sg=ph(dn,L,M)
   b=hcol(up,dnph,L,M,AP,8);out=defaultdict(int)
   for (v,e),x in b.items():
    d,s=ph(e,L,M)
    # ph returns same occupation-label sign up to a fixed complement constant;
    # calculate sign from original, not complement, to match P^T.
    _,s=ph(d,L,M)
    out[v,d]+=sg*s*x
   out[up,dn]-=8*nu
   assert a=={k:v for k,v in out.items() if v}
   count+=1
  print(L,M,'PA' if AP else 'P',nu,nd,'exact columns',count)
print('PASS: H_attr = P^T H_rep P - |U| N_up I')
