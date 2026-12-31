import json
from fractions import Fraction as F
from pathlib import Path
# Prior independent charged and neutral proofs identify these exact outward decimal endpoints.
L6=F('-1.815449248229')
U4=F('-6.024374478503')
U8=F('-1.057894059911090')
L7=F(7,6)*L6
chord7=(U4+3*U8)/4
L9=L7+40
chord9=(U4+160+3*U8)/4
excess=L7-chord7
assert L7>F(-9,4)
assert L9-chord9==excess
assert excess>F('.18')
for mu in [F(-1000),F(0),F(20),F(40),F(1000)]: # illustrative rational algebra; not target selection
    assert L7-7*mu-((U4-4*mu)/4+3*(U8-8*mu)/4)==excess
    assert L9-9*mu-((U4+160-12*mu)/4+3*(U8-8*mu)/4)==excess
def describe(x):return {'fraction':str(x),'decimal':format(float(x),'.16g')}
out={k:describe(v) for k,v in locals().copy().items() if k in ('L6','U4','U8','L7','chord7','L9','chord9','excess')}
out['new_eigensolve']=False
Path('HALL_POST.json').write_text(json.dumps(out,indent=2)+'\n')
print(str(out))
