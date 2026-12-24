"""Independently reload saved MPS trials and re-evaluate exact-guarded interval, no optimization."""
import sys,time,json
from pathlib import Path
from fractions import Fraction as F
import explore as e
p=Path(__file__).resolve().parent
_,bonds=[],e.check_torus()
mpo=e.orig.build_sparse_mpo(64,bonds,8.)
files=['base_f32.npz','wrap_f32.npz','polished_f32.npz','torus1280_f32.npz']
result_file='enhance_result.json' if '--enhance' in sys.argv else 'result.json'
t=time.time()
ids=json.loads((p/result_file).read_text())['best']['ids']
pairs={}
for i in ids:
 a=e.canonical(e.load_mps(p/files[i]))
 for j in ids:
  if j<i:continue
  b=a if i==j else e.canonical(e.load_mps(p/files[j]))
  pairs[i,j]=e.pair(a,b,mpo)
  del b
 del a
out=e.enclosure(pairs,ids)
original=json.loads((p/result_file).read_text())['best']
assert F(out['raw_upper'])==F(original['raw_upper']), (out,original)
result=dict(replay=out,seconds=time.time()-t,rss_kib=e.rss())
(p/('replay_enhance.json' if '--enhance' in sys.argv else 'replay_saved.json')).write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2),flush=True)
