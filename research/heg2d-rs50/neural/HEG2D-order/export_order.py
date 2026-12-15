# SPDX-License-Identifier: Apache-2.0
"""Export the second radial layer with a separate kernel and a tied square."""
import re,shutil,json,numpy as np
from pathlib import Path
def export(tag="layer"):
    src=Path('coupled/motion')
    dest=Path('order')/tag
    dest.mkdir(exist_ok=True)
    z=json.loads(Path('order/next.json').read_text())
    if tag!='layer':
        z=json.loads(Path('order/repeat.json').read_text())
        arms=json.loads(Path('order/arms.json').read_text())
        z.update(n=2,params=dict(compact=arms[tag]))
    p=np.array(z['p'][:6])
    n=z['n']
    a=np.array(z['params']['compact'])
    c=a[6]/p[0]**2
    i,j=np.triu_indices(6)
    np.testing.assert_allclose(a[6:],c*p[i]*p[j]*np.where(i==j,1.,2.),rtol=0,atol=1.e-12)
    code=(src/'state.py').read_text()
    start,tail=code.split('# Last radial flow in fractional coordinates.')
    previous=re.sub(r'\b(MOTION|STEPS|PAIR|SQUARED|angular|drift|advance|recover|recover_jvp|build)\b',r'compact_\1',tail)
    params=f"""
# New two-step layer in fractional coordinates.
MOTION={(p/n).tolist()}
STEPS={n}
PAIR={a[:6].tolist()}
SQUARED={float(c)}

"""
    code=start+'# First radial flow.'+previous+params+tail[tail.index('def angular('):].replace('base=build_split(instance)','base=compact_build(instance)')
    (dest/'state.py').write_text(code)
    for f in src.glob('scaled_*.npz'):shutil.copyfile(f,dest/f.name)
if __name__=='__main__':
    import sys
    for tag in sys.argv[1:] or ['layer']:export(tag)
