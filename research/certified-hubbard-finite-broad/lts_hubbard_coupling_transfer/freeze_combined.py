"""Freeze the finite-PQG dependency snapshot; do not alter local-only source or manifest."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import json
import coupling_transfer as c
p=Path(__file__).resolve().parent;root=p.parent
vals=c.finite_pqg_snapshot();records=[]
for key,(v,source) in sorted(vals.items()):
 path=(root/'lts_hubbard_dual_extension/independent_result.json') if source=='HUB-PQG-EXT12' else root/'lts_hubbard_finite_broad'/source
 records.append(dict(key=key,lower=str(v),source=source,proof_sha256=sha256(path.read_bytes()).hexdigest()))
(p/'finite_pqg_snapshot.json').write_text(json.dumps(records,indent=2)+'\n')
