from fractions import Fraction as F
from pathlib import Path
import hashlib,json,struct
src=Path('/workspace/scratch/11ceae138d77/p36_deeper_ci')
prev=src.parent/'p36_selected_ci'
for e in ('masks.tsv','q.txt','moments.tsv','exact.json'):
    assert (src/f'parent-{e}').read_bytes()==(prev/f'union-{e}').read_bytes()
name='deep'
N,H=266945264147128364931076372,-390408960564279644926807316748
vals=list(t[0] for t in struct.iter_unpack('<d',(src/f'{name}-native.bin').read_bytes()))
mag=max(map(abs,vals));assert vals[max(range(len(vals)),key=lambda i:abs(vals[i]))]>0
q=[]
for v in vals:
    x=F(v)*10**12/F(mag);z=(2*abs(x).numerator+abs(x).denominator)//(2*abs(x).denominator)
    q.append(z if x>=0 else -z)
assert q==list(map(int,(src/f'{name}-q.txt').read_text().split()))
assert sum(v*v for v in q)==N
E=F(H,36*N); U=F(-((-E*10**10).__floor__()),10**10)
a=json.loads((src/f'{name}-exact.json').read_text())
assert E==F(a['raw_total']) and U==F(a['outward_total'])
parent=F(json.loads((src/'parent-exact.json').read_text())['raw_total'])
print(json.dumps({'N':N,'H36':H,'E':str(E),'upward':str(U),'native_ties_away_match':True,'q_SHA256':hashlib.sha256((src/'deep-q.txt').read_bytes()).hexdigest(),'improvement_parent':str(parent-E),'material_gate_met':E<=F('-40.5'),'stretch_gate_met':E<=F('-41.1'),'width':str(U-F('-41.849568'))},indent=2))
