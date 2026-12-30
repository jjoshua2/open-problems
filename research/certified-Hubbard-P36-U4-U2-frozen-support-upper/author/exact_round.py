from fractions import Fraction as F
from pathlib import Path
import json
N,H=map(int,Path('transfer-moments.tsv').read_text().split());assert N>0
E=F(H,36*N)
t=E*10**10;q=-((-t.numerator)//t.denominator);out=F(q,10**10)
assert E<=out and out-E<F(1,10**10)
lower=F('-31.791384');rawlower=F('-88550575360344192921649154473/2785365088392105618523029504')
assert lower<=rawlower<=E
data=dict(N=str(N),H36=str(H),raw_total=str(E),raw_display=float(E),outward_total=str(out),outward_display=f'{q/10**10:.10f}',fixed_material_gate='-55/2',material_pass=E<=F('-27.5'),stretch_gate='-29',stretch_pass=E<=F('-29'),known_lower=str(lower),raw_lower=str(rawlower),width_outward=str(out-lower))
Path('transfer-exact.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))
