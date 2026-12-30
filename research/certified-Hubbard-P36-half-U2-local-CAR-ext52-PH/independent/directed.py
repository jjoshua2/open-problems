from pathlib import Path
from fractions import Fraction as F
import json,hashlib
p=Path('/tmp/p36_local_car')
a=json.loads((p/'struct/exact.json').read_text())
b=json.loads(Path('peer-exact.json').read_text())
assert a==b
lo=F(b['main'])-F(b['resX'])-F(b['resZ'])-F(b['psd_loss'])
assert lo==F(b['lower'])
qroot=b['root_floor'];z=b['root_den'];assert qroot*qroot<=3*z*z<(qroot+1)**2
floor=int((lo*10**6)//1);assert F(floor,10**6)==F(b['decimal'])
total=36*F(floor,10**6);raw=36*lo
old=36*F(json.loads((p/'prior-exact.json').read_text())['decimal'])
gate=F(-209,5)
g=json.loads((p/'gate-receipt.json').read_text())
assert raw==F(g['raw_total']) and total==F(g['conservative_total']) and old==F(g['prior_total']) and total-old==F(g['gain_total'])
assert total>old and raw<gate and total<gate and g['gate_pass'] is False
print('all exact fraction components match',b)
print('raw physical total',raw,float(raw),'outward total',total,'prior',old,'gain',total-old,'gap raw to gate',gate-raw,'gap outward',gate-total)
assert hashlib.sha256((p/'prior.npz').read_bytes()).hexdigest()=='5b10f1c51e941456f426acfaadf98a294960874ef581a13095793ae43aebaea0'
assert hashlib.sha256((p/'struct/candidate.npz').read_bytes()).hexdigest()=='099107762f60e7242aff71e6ac799086321d930c1b43a5b946573543ef469cfb'
s=json.loads((p/'struct/solve-receipt.json').read_text());assert s['iterations']==2000 and s['certificate_stop']==48 and s['no']==[114,114,54,54]
print('prior seed and sole candidate frozen hashes verified, fixed proposal settings checked; no rerun')
