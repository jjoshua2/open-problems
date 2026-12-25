import json,hashlib,math
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from collections import Counter
# Exact lower symbol of square J1J2: A(k)=2(x+y)+4J xy,
# bilinear interpolant at x,y=±1, min corners attained actual even8.
for J in [F(2,5),F(9,20),F(12,25),F(1,2),F(13,25),F(11,20),F(3,5)]:
 corners=[2*(a+b)+4*J*a*b for a,b in product([-1,1],repeat=2)]
 assert min(corners)==-4*max(J,1-J)
# Exact same 8x8 periodic graph, degree4 each shell and no short winding.
first={(1,0),(-1,0),(0,1),(0,-1)};second={(1,1),(-1,-1),(1,-1),(-1,1)}
E={}
for p in product(range(8),repeat=2):
 for z in first|second:
  q=((p[0]+z[0])%8,(p[1]+z[1])%8);assert p!=q;k=tuple(sorted((p,q)));w=1 if z in first else 2
  if k in E:assert E[k]==w
  E[k]=w
assert Counter(E.values())=={1:128,2:128}
D=Counter((p,w)for edge,w in E.items()for p in edge);assert all(D[p,w]==4 for p in product(range(8),repeat=2)for w in [1,2])
B={(0,0)}
for _ in range(6):B|={(x+dx,y+dy)for x,y in B for dx,dy in first|second}
assert all(x%8 or y%8 for x,y in B if (x,y)!=(0,0))
# Exact audited MPS component rows; no numerical interpolation of U.
def read(p,sha):
 raw=Path(p).read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==sha;return json.loads(raw)
a=read('U04.json','b59afc8adce804a35f612ec1e287bd273415e56d')
b=read('U055.json','d8d83f5725534b9a1122c2e9489fc09186615ddf')
anchors={F(2,5):F(-467,1000),F(1,2):F(-448,1000),F(3,5):F(-447,1000)}
rows=[]
for r in json.load(open('source_receipt.json')):
 J=F(r['id'].split('_')[-1]);src=read('official/'+r['id'].split('_')[-1]+'.json',r['sha'])
 assert src['instance_id']==r['id'] and src['n_sites']==64 and src['boundary']=='P' and src['model']=='J1J2' and src['lattice']=='square' and F(str(src['params']['J2']))==J
 vals=[F(x['NN'])+J*F(x['NNN'])for x in [a,b]]
 # Each full component rational independently audited. Conservative outward decimal for new comparison, not an energy record submission.
 E0=min(vals);U=F(math.ceil(E0*10**12),10**12);assert U>=E0
 for x,v in zip([a,b],vals):
  row=[r0 for r0 in x['rows']if F(r0['instance'].split('_')[-1])==J]
  if row:assert v<=F(row[0]['U'])
 if J in anchors:alpha=anchors[J];chord=[str(J),str(J)]
 else:
  lo=max(j for j in anchors if j<J);hi=min(j for j in anchors if j>J);s=(J-lo)/(hi-lo)
  assert 0<s<1 and (1-s)*lo+s*hi==J
  alpha=(1-s)*anchors[lo]+s*anchors[hi];chord=[str(lo),str(hi)]
 gap=alpha-U;assert gap>0
 T=F(math.floor(gap*F(10,7)*10**6),10**6);assert U+F(7,10)*T<alpha
 rows.append(dict(instance=r['id'],source_sha=r['sha'],J=str(J),class_lower=str(alpha),chord=chord,chosen_MPS='.4'if vals[0]<=vals[1]else'.55',U=str(U),gap=str(gap),T_sufficient=str(T),raw_total_U=str(256*U)))
 print(r['id'],'alpha',float(alpha),'U',float(U),'gap',float(gap),'T',float(T))
Path('transfer_rows.json').write_text(json.dumps(rows,indent=2)+'\n')
print('seven actual source and convex endpoint chord comparisons PASS')
