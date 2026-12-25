from itertools import combinations,product
from collections import defaultdict,Counter
from pathlib import Path
from fractions import Fraction as F
import json,hashlib
p=Path('qmbl_pyrochlore_generic_frozen')
w=json.loads((p/'pyroG321_integer.json').read_text());g=w['graph']
assert g==json.loads((p/'graphS321.json').read_text())
geo=json.loads((p/'geometry.json').read_text());offs=json.loads((p/'block_geometry.json').read_text())['offsets']
add=lambda a,b:tuple(u+v for u,v in zip(a,b))
sub=lambda a,b:tuple(u-v for u,v in zip(a,b))
unit=[(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
dirs=list(combinations(range(4),3))
def ring(k):
 a=(0,0,0);ret=[]
 for z,i in enumerate(dirs[k]*2):
  if z%2==0:ret.append((a,i));a=add(a,unit[i])
  else:a=sub(a,unit[i]);ret.append((a,i))
 assert a==(0,0,0) and len(set(ret))==6
 return ret
def label(x):return (x[2]%2,(x[0]+3*x[1]+x[2])%6)
def det(B):
 a,b,c=B
 return sum((-1)**i*a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3])*(-1)**i for i in range(3))
basis=g['basis'];assert abs(det(basis))==12 and all(label(x)==(0,0) for x in basis)
# Every quotient spin (12 residue tags x 4 directions) is covered once.
rings=[]
for i,(k,l) in enumerate(geo['labels']):
 assert label(offs[i])==(l//6,l%6)
 rings.append([(add(offs[i],a),z) for a,z in ring(k)])
assert Counter((label(a),z) for r in rings for a,z in r)==Counter(product(product(range(2),range(6)),range(4)))
pairs=geo['pairs'];assert sorted(x for i,j,k,l,d in pairs for x in (i,k))==list(range(8))
blocks=[]
for i,j,k,l,d in pairs:
 assert add(offs[i],d)==tuple(offs[k])
 blocks.append([rings[i][(j-1+h)%6] for h in range(6)]+[rings[k][(l-1+h)%6] for h in range(6)])
coords=g['coords'];assert len(coords)==len(set(map(tuple,coords)))==24 and set(map(tuple,coords))==set(product(range(3),range(2),range(1),range(4)))
sites={}
for j,co in enumerate(coords):
 t=tuple(sum(a*b[i] for a,b in zip(co[:3],basis)) for i in range(3))
 for h,(a,z) in enumerate(blocks[co[3]]):
  sp=(add(a,t),z);assert sp not in sites
  sites[sp]=(j,h)
# tetra vertices at A coordinate and B coordinate plus corresponding edge direction
tet=defaultdict(list)
for (a,z),idx in sites.items():
 tet[(0,a)].append(idx);tet[(1,add(a,unit[z]))].append(idx)
edges=Counter(tuple(sorted((v,f))) for t in tet.values() for v,f in combinations(t,2))
assert len(sites)==288 and len(edges)==656 and max(edges.values())==1
ex=Counter()
for j in range(24):
 for a,b in geo['internal_edges']:ex[tuple(sorted(((j,a),(j,b))))]+=1
for i,j,A,B in g['links']:
 for a,b in product(A,B):ex[tuple(sorted(((i,a),(j,b))))]+=1
assert edges==ex
# Distinct external bonds counted half per tile via regular degree=6.
degree=Counter(v for e in edges for v in e);assert max(degree.values())<=6
assert sum(6-degree[v] for v in sites.values())==416
assert 3*len(sites)-len(edges)==208
# Bond normalization and independent exact tetra affine transfer from original audited witnesses
r=json.load(open('qmbl_pyrochlore_generic_receipt/result.json'));v=r['component_integers'];norm=int(v['norm_self'])+int(v['norm_cross']);h=int(v['H_self'])+int(v['H_cross'])
assert norm>0
e=F(h,288*norm);u=F(-(-e.numerator*10**9//e.denominator),10**9);mu=4*(u+2)
assert u==F(r['physical_upper']) and 4*u==F(r['raw_upper']) and u<F(r['prior_upper'])
old=json.load(open('qmbl_pyrochlore_s1_tdl/tetra_sector_certified.json'))
values={}
for row in old:
 c,lam=map(F,(row['c'],row['lambda_']));val=c/2+lam*mu
 values[row['name']]=str(-val if row['name']=='p1_lower' else val)
print('independent geometry quotient, exact 656 bonds, 208 boundary PASS')
print('upper',u,'raw',4*u,'mu',mu,'tetra',values)
print('author conditional tetra',r['conditional_tetra_sector_bounds'])
f=(p/'official.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(f)).encode()+b'\0'+f).hexdigest()=='01d13f6993f650371be90c57fb622f8605c7de65'
print('source SHA PASS',json.loads(f)['instance_id'])
