import sys,json,hashlib
from pathlib import Path
base=Path.cwd();sys.argv=['exact.py','cbF33_integer.json']
src=(base/'exact.py').read_text()
src=src.replace("ts=time.perf_counter()","""T=[x.transpose(2,1,0) for x in reversed(T)]
TF=[x.transpose(2,1,0) for x in reversed(TF)]
qs=[[-m for m in q1] for q1 in reversed(qs)]
mpo=[(r,l,[(b,a,O) for a,b,O in W]) for l,r,W in reversed(mpo)]
ts=time.perf_counter()""")
# No filesystem writes: freshly derived local cache compare bytewise, final exact scalars compare frozen receipt.
def verifywrite(self,s,*args,p0=base,**kwargs):
 if self.name=='local_cache.json':
  p=p0.parent/'qmbl_checkerboard_half_generic_mps/local_cache.json'
  assert s.encode()==p.read_bytes()
  print('FRESH LOCAL CACHE byte identity PASS',hashlib.sha256(s.encode()).hexdigest(),flush=True)
 elif self.name=='result.json':
  ref=json.loads((p0.parent/'qmbl_checkerboard_half_generic_receipt/result.json').read_text())
  x=json.loads(s)
  assert all(x[k]==ref[k]for k in ('norm_self','H_self','norm_cross','H_cross','physical_upper','raw_upper','N','internal','crossing'))
  print('REVERSE all four exact integer components, fraction, geometry PASS',flush=True)
 else:raise RuntimeError(self)
 return len(s)
Path.write_text=verifywrite
__file__=str(base/'exact.py')
exec(compile(src,__file__,'exec'))
