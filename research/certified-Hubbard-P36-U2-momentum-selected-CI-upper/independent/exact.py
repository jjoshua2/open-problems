from pathlib import Path
from fractions import Fraction as F
import struct,json,hashlib
src=Path('/workspace/scratch/11ceae138d77/p36_selected_ci')
records={}
for name,N,H in [('core',253064808858417970433345728,-358845898961236682074484242304),('union',279275830372239725734238759,-403129702721194150929663544868)]:
    vals=list(v[0] for v in struct.iter_unpack('<d',(src/f'{name}-native.bin').read_bytes()))
    mag=max(map(abs,vals))
    assert vals[max(range(len(vals)),key=lambda i:abs(vals[i]))]>0
    q=[]
    for v in vals:
        x=F(v)*10**12/F(mag)
        z=(2*abs(x).numerator+abs(x).denominator)//(2*abs(x).denominator)
        q.append(z if x>=0 else -z)
    assert q==list(map(int,(src/f'{name}-q.txt').read_text().split()))
    assert sum(v*v for v in q)==N
    E=F(H,36*N); U=F(-((-E*10**10).__floor__()),10**10)
    a=json.loads((src/f'{name}-exact.json').read_text())
    assert E==F(a['raw_total']) and U==F(a['outward_total'])
    records[name]={'N':N,'H36':H,'E':str(E),'upward':str(U),'native_ties_away_match':True,'q_SHA256':hashlib.sha256((src/f'{name}-q.txt').read_bytes()).hexdigest()}
E=F(records['union']['E']); U=F(records['union']['upward']); lower=F('-41.849568')
records['comparison']={'improvement_core':str(F(records['core']['E'])-E),'material_gate_met':E<=F('-40.5'),'stretch_gate_met':E<=F('-41.1'),'width':str(U-lower)}
assert not records['comparison']['material_gate_met']
print(json.dumps(records,indent=2))
