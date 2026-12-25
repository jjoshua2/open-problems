"""Independent exact check of new constraint and source pinning; run within original lines/, PYTHONPATH=. """
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
import json,hashlib
import numpy as np
from angular import corrected
from checkwide import local_terms,dyadic_components,integer_block
from geom import structure
from transport import mate
from bounds import rational_cost
root=Path('..')
r=json.loads((Path('../../../qmbl_honeycomb_easyaxis_130/candidate130.json')).read_text())
old=json.loads(Path('Z1024/expected.json').read_text())
E=json.loads(Path('Z1024/energy.json').read_text())
assert E['line']==r['line']==old['line']
assert hashlib.sha256(Path('Z1024/energy.json').read_bytes()).hexdigest()==r['strip_sha256']
assert all(r[k]==old[k] for k in set(old)-{'nulls','mu','limits','target','results'})
assert set(r['limits'])=={'13/10','33/25'}
lam=F(r['iso_lambda'],10**7); L=F(r['iso_floor']); mu=F(r['mu'],10**7)
assert lam>=0 and mu>=0 and L==F(-5539377,10**7)
assert r['target']=='1/1000'
sites,groups,_=structure('sun',4)
edges=[(i,j) for i,j in combinations(range(12),2) if sites[j] in {mate(sites[i],k) for k in range(3)}]
assert len(sites)==12 and len(edges)==12
print('Unchanged source spectral data and strip energy; independent actual nearest-neighbor edge count 12')
# New exact coefficients independent from existing orbit code: C_iso = -2L/3 + (1/12) H_iso(cluster)
# new M = old M + 2lambda L/3 -lambda/12 H_cluster; H_cluster each bond S.S.
# S.S has diagonal ±1/4 and offdiag +1/2 for antiparallel.
for ds in r['limits']:
 d=F(ds); U=F(E['line'][0])+d*F(E['line'][1]); scale=F(__import__('math').isqrt(2*10**20*d.denominator//d.numerator)+1,10**10)
 assert d*scale**2>=2
 cap,ux,vz=rational_cost(r,d);assert cap>=0 and ux>=0 and vz==0
 _,c,t=corrected(local_terms)(r,d,U,F(r['target']))
 tnew=defaultdict(F,t)
 for i,j in edges:
  tnew[0,(i,j),()]-=lam/48
  tnew[1,(i,j),()]-=lam/24
 cnew=c+2*lam*L/3
 diag,rnd=dyadic_components(cnew,tnew)
 for k in range(13):
  raw=[z for z in range(4096) if z.bit_count()==k]
  # Construct exact isolated added correction with common integer denominator.
  den=__import__('math').lcm((lam/48).denominator,(2*lam*L/3).denominator)
  ctr=int(2*lam*L*den/3); zz=int(lam*den/48); xy=2*zz
  n=len(raw);idx={z:i for i,z in enumerate(raw)}
  H=np.zeros((n,n),dtype=np.int64)
  # den~1e15, entries <2^63
  for i,z in enumerate(raw):
   H[i,i]=ctr
   for a,b in edges:
    if ((z>>a)^(z>>b))&1:
     H[i,i]+=zz
     H[i,idx[z^(1<<a)^(1<<b)]]-=xy
    else:H[i,i]-=zz
  # Alternative symbolic term evaluation for correction.  Must match every entry.
  actual=np.eye(n,dtype=np.int64)*ctr
  for key,v in tnew.items():
   dv=(v-t.get(key,F(0)))*den
   if not dv:continue
   kind,(a,b),empty=key;assert empty==() and dv.denominator==1
   for i,z in enumerate(raw):
    opposite=((z>>a)^(z>>b))&1
    if kind==0:actual[i,i]+=int(dv)*(1-2*opposite)
    elif opposite:actual[i,idx[z^(1<<a)^(1<<b)]]+=int(dv)
  assert np.array_equal(actual,H)
  # Full rounded matrix bitflip invariance (ordering reverses).
  M=integer_block(12,k,diag,rnd,'sun')
  if k>6:assert np.array_equal(M,low[12-k][::-1,::-1])
  else:
   if k==0:low={}
   low[k]=M
 print('PASS',ds,'independent direct matrix correction all 13 sectors, full rounded bit flip, scale^2 Delta >=2, positive cap',float(cap),float(ux))
