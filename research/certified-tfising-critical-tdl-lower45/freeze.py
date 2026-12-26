import numpy as np,json,base64,zlib,hashlib
from itertools import product
from collections import Counter
from math import lcm
from pathlib import Path
A=np.load('best.npz');R,C=4,5;N=R*C
Q=120000000;hQ=Q*152219//50000;assert hQ*50000==Q*152219
p=list(product(range(R),range(C)));idx={x:i for i,x in enumerate(p)}
coeff=Counter()
for x,y in p:
 for dx,dy in [(1,0),(0,1)]:
  if (x+dx,y+dy) in idx:
   count=C*(R-1)if dx else R*(C-1);assert Q%count==0
   coeff[sum(1<<i for i in [idx[(x,y)],idx[(x+dx,y+dy)]])]-=Q//count
for (_key,o0,o1),w in zip(json.loads(str(A['desc'])),A['x']):
 l=lcm(len(o0),len(o1));t=int(round(w*Q/l))*l
 for o,c in [(o0,-t//len(o0)),(o1,t//len(o1))]:
  for s in o:coeff[sum(1<<i for i in s)]+=c
xs=[None]*N
for o,w in zip(json.loads(str(A['xdesc'])),A['z']):
 c=-int(round(float(w)*Q/len(o)))
 for (i,) in o:xs[i]=c
xs[np.argmin(xs)]+=-hQ-sum(xs);assert max(xs)<=0 and sum(xs)==-hQ
v=np.abs(A['v'])/np.sqrt(A['counts']);v=np.rint(v/v.max()*2**26).astype('<u4');assert v.min()>0
raw=v.tobytes();armor=base64.b64encode(zlib.compress(raw,9)).decode()
assert len(armor)>0
parts=[]
for j in range(0,len(armor),100000):
 f=f'v{j//100000:02}.base64';Path(f).write_text(armor[j:j+100000]+'\n');parts.append(f)
j={'R':R,'C':C,'Q':Q,'X':xs,'Z':[[k,v]for k,v in sorted(coeff.items())if v],'v_parts':parts,'v_raw_SHA256':hashlib.sha256(raw).hexdigest(),'n_orbits':len(v),'v_min':int(v.min()),'v_max':int(v.max()),'proposal':float(A['E'])}
Path('witness.json').write_text(json.dumps(j,indent=2)+'\n')
print('freeze',j['proposal'],len(v),len(armor),len(parts),j['v_min'],j['v_max'])
