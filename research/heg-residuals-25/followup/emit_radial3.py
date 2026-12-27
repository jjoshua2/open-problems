"""Emit the wider 3D model using real separable moments and the parent's raw triples."""
from pathlib import Path
import numpy as np
from transfer3 import MODEL,P,NAMES
import json

import sys
adapted = '--adapt' in sys.argv
data = json.loads((Path('followup/adapt-50.json') if adapted else MODEL).read_text())
assert NAMES==data['features']
model = data['models']['full' if adapted else 'both']
a,b,*coef = model['coef']
mu = model['center']
src = Path('followup/cubic.py').read_text()
assert src.count('    def bisp8(pos):')==1 and src.count('        delta = xp.tanh(')==1
start = src.index('        delta = xp.tanh(')
end = src.index('        base += delta',start)
new = f'''        delta = xp.tanh((({a})*c466 + ({b})*c888)/n**1.5
                        + radial(pos) - ({mu}))
'''
src = src[:start]+new+src[end:]
src = src.replace('    def bisp8(pos):',f'''    # Compress all sign reflections into sums of squared sine/cosine moments.
    # Coefficients are normalized over the same half-space as the training code.
    q6 = np.array([h for h in product(range(-5,6),repeat=3)
                   if h>(0,0,0) and sum(z*z for z in h)<36])
    m6 = (q6*q6).sum(1)
    labels = {list(P)!r}
    coeff = np.asarray({coef!r}).reshape(2,-1)
    columns = []
    for name in labels:
        if name.startswith('K'):
            weights = (m6>13)*np.maximum(0.,1-np.abs(2*np.sqrt(m6)-int(name[1:])))
        else:
            weights = (np.sort(np.abs(q6),axis=1)==[int(z) for z in name]).all(1)
        columns.append(weights/weights.sum())
    grid = np.zeros((2,6,6,6))
    for h,weight in zip(q6,np.column_stack(columns)@coeff.T/n):
        grid[:,abs(h[0]),abs(h[1]),abs(h[2])] += weight
    grid = xp.asarray(grid)
    freq_grid = xp.asarray(k*np.arange(6))

    def radial(pos):
        phase = pos[:,:,None]*freq_grid
        waves = xp.concatenate([xp.cos(phase),xp.sin(phase)],axis=2)
        xy = (waves[:,0,:,None]*waves[:,1,None,:]).reshape(n,144)
        z = waves[:,2]
        up,down = xy[:u].T@z[:u],xy[u:].T@z[u:]
        moments = xp.stack([up+down,up-down]).reshape(2,2,6,2,6,2,6)
        power = (moments*moments).sum(axis=(1,3,5))
        return (power*grid).sum()

    def bisp8(pos):''')
if adapted:
    src = src.replace('7_7_40','7_7_60').replace('rs=40','rs=60')
    Path('followup/adapt60.py').write_text(src)
else:
    Path('followup/radial3.py').write_text(src)
