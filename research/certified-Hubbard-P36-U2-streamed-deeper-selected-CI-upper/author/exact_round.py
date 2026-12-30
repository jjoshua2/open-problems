import json,sys
from pathlib import Path
from fractions import Fraction as F
mode=sys.argv[1]
N,H=map(int,Path(mode+'-moments.tsv').read_text().split());assert N>0
E=F(H,36*N)
# ceil exact rational ×10^10, including negative numerator.
t=E*10**10;q=-((-t.numerator)//t.denominator);out=F(q,10**10)
assert E<=out and out-E<F(1,10**10)
parent=F(json.loads(Path('parent-exact.json').read_text())['raw_total'])
assert parent==F('-100782425680298537732415886217/2513482473350157531608148831')
data=dict(mode=mode,parent_raw=str(parent),improvement_parent=str(parent-E),improvement_display=float(parent-E),strictly_better=E<parent,N=str(N),H36=str(H),raw_total=str(E),raw_display=float(E),outward_total=str(out),outward_display=f'{q/10**10:.10f}',fixed_material_gate='-81/2',material_pass=E<=F('-40.5'),stretch_gate='-411/10',stretch_pass=E<=F('-41.1'),known_lower='-41.849568',width_outward=str(out-F('-41.849568')))
Path(mode+'-exact.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2),flush=True)
