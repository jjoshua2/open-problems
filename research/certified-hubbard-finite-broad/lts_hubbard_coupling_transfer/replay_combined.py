"""Replay exact coupling table with frozen finite witness proof constants."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import json
import coupling_transfer as c
p=Path(__file__).resolve().parent;root=p.parent
def snapshot():
 records=json.loads((p/'finite_pqg_snapshot.json').read_text());out={}
 for r in records:
  source=r['source'];v=F(r['lower'])
  path=(root/'lts_hubbard_dual_extension/independent_result.json') if source=='HUB-PQG-EXT12' else root/'lts_hubbard_finite_broad'/source
  assert sha256(path.read_bytes()).hexdigest()==r['proof_sha256']
  assert F(json.loads(path.read_text())['decimal'])==v
  out[tuple(r['key'])]=(v,source)
 return out
c.finite_pqg_snapshot=snapshot
c.main()
