"""Check existing χ1280 forward-only checkpoint; no optimization."""
import explore as e
from fractions import Fraction as F
import time,json
p=e.P;t=time.time();mpo=e.orig.build_sparse_mpo(64,e.check_torus(),8.)
a=e.canonical(e.load_mps(p/'torus1280_forward_f32.npz'))
b=e.canonical(e.load_mps(p/'wrap_f32.npz'))
pairs={(1,1):json.loads((p/'result.json').read_text())['pairs']['(1, 1)'],(4,4):e.pair(a,a,mpo),(1,4):e.pair(b,a,mpo)}
diag=e.enclosure(pairs,[4]);mix=e.enclosure(pairs,[1,4]);best=min([diag,mix],key=lambda x:F(x['raw_upper']))
out=dict(diagonal=diag,mix=mix,best=best,pairs={str(k):v for k,v in pairs.items()},seconds=time.time()-t,rss_kib=e.rss())
(p/'forward_result.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
