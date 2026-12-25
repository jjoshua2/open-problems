from pathlib import Path
import json, numpy as np
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
p=Path('qmbl_hubbard_doublon_transfer')
for f in sorted(p.glob('*4_*.json')):
 data=json.loads(f.read_text()); W=data['weights']; z=data['z']; vs=list(map(F,data['sectors']))
 # independent build all unordered lattice edge weight via coordinate permutations
 edges={}
 for a in range(16):
  for b in range(a+1,16):
   xa,ya=divmod(a,4);xb,yb=divmod(b,4)
   if abs(xa-xb)+abs(ya-yb)!=1:continue
   x0,x1,y0=(xa,xb,ya) if xa!=xb else (ya,yb,xa)
   edges[a,b]=W[2*(x0==1)+(y0 in (1,2))]
 assert sum(edges.values())==2*z
 deg=[sum(w for (i,j),w in edges.items() if a in (i,j))for a in range(16)]
 typ=f.name[0]; scale={'L':1,'G':16,'H':32}[typ]
 cfs=[(16*d-4*z) if typ!='L' else 0 for d in deg]
 counts=0
 for k,v in enumerate(vs):
  ms=[s for s in range(1<<16)if s.bit_count()==k];fpath=p/(f.stem+f'_k{k}.npy')
  if k in (0,16):assert v==0 and sum(cfs)==0;continue
  q=np.load(fpath);assert q.shape==(len(ms),) and q.min()>0
  qm={s:int(a)for s,a in zip(ms,q)}
  vsc=v*scale
  margin=None
  for s,qs in qm.items():
   out=sum(cfs[i]for i in range(16)if s>>i&1)*qs
   out-=sum(scale*w*qm[s^(1<<i)^(1<<j)]for (i,j),w in edges.items()if ((s>>i)^(s>>j))&1)
   res=out*vsc.denominator-qs*vsc.numerator
   assert res>=0
   margin=res if margin is None else min(margin,res)
  counts+=len(q)
 print('PASS independent arbitrary-precision HCB',f.name,'sector count',len(vs),'rows',counts,'z',z,flush=True)
