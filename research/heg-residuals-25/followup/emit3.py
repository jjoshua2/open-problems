"""Generate the frozen charge-only state without recomputing any Fourier phases."""
from pathlib import Path
import json, hashlib
import numpy as np

base = Path('51/state.py').read_bytes()
assert hashlib.sha256(base).hexdigest()=='2c1fcb182196e1e482e865620157895e7946731906a55af6ded4f195f2540ca1'
spec = json.loads(Path('closure3-frozen.json').read_text())
mu = json.loads(Path('followup/evidence/subsets.json').read_text())['centers']
a,b = spec['coefficients'][:2]
center = a*mu[0]+b*mu[1]
src = base.decode()
assert src.count('b_w @ bisp8(pos)')==1
src = src.replace("    p = instance['params']", """    if instance['instance_id'] != 'HEG3D/sc_14_P_7_7_40':
        raise ValueError("expected the balanced 14-electron cubic cell at rs=40")
    p = instance['params']""")
src = src.replace('    def bisp8(pos):','''    # Only existing powers and raw charge triples enter the new correction.
    i4, i6, i8 = [int(np.flatnonzero(shells == j)[0]) for j in (4,6,8)]
    n4, n6, n8 = [int((m == j).sum()) for j in (4,6,8)]
    j466, j888 = [bisp_keys.index(h) for h in ((4,6,6),(8,8,8))]

    def bisp8(pos):''')
src = src.replace('        t = v[:32]', f'''        triples = bisp8(pos)
        # power sums |rho|^2 - n over the half shell. Removing contractions
        # from raw triples therefore leaves a single subtraction of n.
        c466 = triples[j466] - n - power[i4]/n4 - 2*power[i6]/n6
        c888 = triples[j888] - n - 3*power[i8]/n8
        delta = xp.tanh((({a})*c466 + ({b})*c888)/n**1.5 - ({center}))
        base += delta
        t = v[:32]''').replace('b_w @ bisp8(pos)','b_w @ triples')
Path('followup/cubic.py').write_text(src)
