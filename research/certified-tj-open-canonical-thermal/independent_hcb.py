from fractions import Fraction as F
from pathlib import Path
from itertools import product,combinations
from collections import Counter
import json, numpy as np, hashlib,tarfile
D=Path("qmbl_hubbard_doublon_transfer")
raw=Path("qmbl_hubbard_doublon_transfer.tar.gz").read_bytes();assert hashlib.sha256(raw).hexdigest()=="8b53ceed00b1489abec630295fd8cd1a013351ce0cfff41b7acd3acf7c54af66"
r=json.loads((D/"G4_1,2,2,3.json").read_text());assert r["L"]==4 and r["weights"]==[1,2,2,3] and r["z"]==22
# Verify relevant local binary data equal archive tar members.
with tarfile.open("qmbl_hubbard_doublon_transfer.tar.gz","r:gz")as t:
 for f in [D/"G4_1,2,2,3.json"]+sorted(D.glob("G4_1,2,2,3_k*.npy")):
  name=next(m.name for m in t.getmembers()if m.name.endswith("/"+f.name)or m.name==f.name)
  assert t.extractfile(name).read()==f.read_bytes()
sites=list(product(range(4),repeat=2));ix={p:i for i,p in enumerate(sites)}
edges=[];deg=[0]*16;w=[1,2,2,3]
for u,v in combinations(sites,2):
 if sum(abs(i-j)for i,j in zip(u,v))!=1:continue
 if u[0]!=v[0]:a=min(u[0],3-v[0]);b=min(u[1],3-u[1])
 else:a=min(u[1],3-v[1]);b=min(u[0],3-u[0])
 W=w[2*a+b];i=ix[u];j=ix[v];edges.append((i,j,W,u[0]!=v[0]));deg[i]+=W;deg[j]+=W
assert len(edges)==24 and sum(q for i,j,q,d in edges if d)==sum(q for i,j,q,d in edges if not d)==22
v=list(map(F,r["sectors"]));assert len(v)==17 and v[0]==v[-1]==0
for h in range(1,16):
 states=sorted(sum(1<<i for i in s)for s in combinations(range(16),h))
 p=list(map(int,np.load(D/f"G4_1,2,2,3_k{h}.npy")));assert len(p)==len(states)and min(p)>0
 d=dict(zip(states,p));m=None
 for x in states:
  # physical local gauge alpha=1, unscaled rational H, multiply16 for integral
  y=d[x]*sum((16*deg[i]-88)for i in range(16)if (x>>i)&1)
  for i,j,W,_ in edges:
   if ((x>>i)^(x>>j))&1:y-=16*W*d[x^(1<<i)^(1<<j)]
  assert F(y,16*d[x])>=v[h]
print('all15 actual weighted HCB gauge sectors exact literal positive rows PASS')
# Every translated edge direction total22; gauge coefficient per site sums zero.
assert sum(16*g-88 for g in deg)==0
a=v[1]/22; b=(v[2]-v[1])*16/22; a-=b/16
assert all(a+b*F(k,16)<=v[k]/22 for k in range(17))
K=a+b*F(1,8);assert K==F(-168572841109,352000000000)
print('exact weighted cover 22, zero gauge, all17 supporting line',a,b,K,'PASS')
