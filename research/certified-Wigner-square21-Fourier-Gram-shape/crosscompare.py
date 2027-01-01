import json,sys,hashlib
from fractions import Fraction as F
from pathlib import Path
a_path=Path(sys.argv[1]);b_path=Path(sys.argv[2]);o=Path(sys.argv[3])
a=json.loads(a_path.read_text())
rs=[json.loads(x) for x in b_path.read_text().splitlines()]
b=next(x for x in rs if x['event']=='target')
assert a['instance']==b['id']=='HEG2D/square_21_P_21_0_75' and a['N']==b['N']==21
assert a['gate_positive'] and b['strict_positive_geometry'] and a['gate_material']==b['gate_material']==False
assert F(a['shape_density_one'])==F(b['primal'])==F(b['dual'])>0
assert F(a['demand'])==F(b['demand']) and F(a['lambda_dual'])==F(b['lambda'])
assert list(map(F,a['sqrt3']))==list(map(F,b['sqrt3'])) and list(map(F,a['sqrtpi']))==list(map(F,b['sqrt_pi']))
assert len(a['rows'])==len(b['weights'])==80
for x,y in zip(a['rows'],b['weights']):
 assert x['q']==y['q'] and x['multiplicity']==y['M'] and F(x['gap2'])==F(y['gap2_down']) and F(x['weight'])==F(y['C']) and F(x['x'])==F(y['X'])
assert F(a['physical']['shape'])==F(b['components']['shape'])
assert F(a['physical']['classical'])==F(b['components']['triangular'])
assert sum(z[0] for z in a['physical']['up_shell'])==b['free_shell']['K']
assert F(a['registered_lower'])==F(b['incumbent'])
assert F(a['candidate_outward'])==F(b['standalone_lower_1e9'])
assert F(a['gain'])==F(b['gain'])
assert rs[-1]['status']=='NONWIN' and a['status']=='PROOF-COMPLETE'
# Each positive kinetic bound uses its own certified pi lower, not a claim of byte equality across different Machin truncations.
assert abs(F(a['physical']['K'])-F(b['components']['kinetic']))<F(1,10**35)
x=dict(status='PASS-GEOMETRY-MATERIAL-NONWIN',rows=80,shape_density_one=a['shape_density_one'],physical_shape=a['physical']['shape'],standalone_outward=a['candidate_outward'],incumbent=a['registered_lower'],gain=a['gain'],A_SHA=hashlib.sha256(a_path.read_bytes()).hexdigest(),B_SHA=hashlib.sha256(b_path.read_bytes()).hexdigest())
o.write_text(json.dumps(x,indent=2)+'\n');print(x)
print('shape Ha/e',float(F(x['physical_shape'])),'gap µHa/e',float(-F(x['gain'])*10**6))
