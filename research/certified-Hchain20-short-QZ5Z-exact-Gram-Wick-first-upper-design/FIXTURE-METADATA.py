# Metadata-only deterministic generator; no arithmetic beyond hashes/serialization, no scientific fixture execution.
import json,hashlib
from pathlib import Path
def fixtures():
 for tag,R,alpha,n,h in [('X',0.95,'2/5',60224,'40fb8eb2b805f2a5abf7c70aa6c757282a3783e9e9dc95ae8fd8baabe48840f3'),('Y',1.85,'9/10',60225,'e9176b9cdbae7c7178c008bb55efca610f9028c01c8cd751b04df4f1cb425a11')]:
  x=dict(boundary='O',instance_id='Hchain/UNRELATED-GRAM-'+tag,lattice='chain',model='Hchain',n_sites=32,params=dict(N_dn=16,N_up=16,R=R,alpha=alpha,basis='UNRELATED-positive-s'),rows=[dict(synthetic_padding=tag*60000)])
  b=(json.dumps(x,separators=(',',':'),allow_nan=False)+'\n').encode('ascii')
  assert len(b)==n and hashlib.sha256(b).hexdigest()==h
  yield tag,b
if __name__=='__main__':
 import sys
 p=Path(sys.argv[1]);assert p.is_dir()
 for tag,b in fixtures():
  for role in ('main','pin'):
   with (p/f'GRAM-SYNTH-{tag}-{role}.json').open('xb') as f:f.write(b)
