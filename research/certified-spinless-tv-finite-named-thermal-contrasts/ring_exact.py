import json,sys,base64,zlib,hashlib,struct
from fractions import Fraction as F
from itertools import combinations
for r in json.loads(sys.argv[1]):
 N=r['N'];k=r['n'];V=r['V'];assert N==16 and k==8
 raw=zlib.decompress(base64.b64decode(r['half']));assert hashlib.sha256(raw).hexdigest()==r['half_sha256']
 q=list(struct.unpack('<'+str(len(raw)//4)+'i',raw));q+=q[::-1];W=sorted(sum(1<<j for j in a)for a in combinations(range(N),k));v=dict(zip(W,q))
 assert len(v)==len(W)==len(q)
 nn=sum(x*x for x in q);assert nn==r['norm']>0
 # literal CAR action c_i† c_j, no inferred nearest-column sign.
 def hop(p,i,j):
  if not(p>>j&1) or(p>>i&1):return None
  s=(-1 if (p&((1<<j)-1)).bit_count()%2 else 1);p^=1<<j
  s*=(-1 if (p&((1<<i)-1)).bit_count()%2 else 1)
  return p^(1<<i),s
 rawH=0
 for p,x in v.items():
  assert v[p^((1<<N)-1)]==x
  for j in range(N-1):
   rawH+=V*(2*(p>>j&1)-1)*(2*(p>>(j+1)&1)-1)*x*x
   for a,b in [(j,j+1),(j+1,j)]:
    h=hop(p,a,b)
    if h:rawH-=4*h[1]*x*v[h[0]]
 assert rawH==r['Hraw']
 # exact average density per endpoint/all sites =1/2; fixed k so seam hopping zero.
 for j in range(N):assert 2*sum(x*x for p,x in v.items()if p>>j&1)==nn
 assert F(rawH,4*N*nn)+F(V,4)==F(r['site'])
 print(V,'literal CAR exact',r['site'])
