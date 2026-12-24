import numpy as np, glob, sys
sys.path.insert(0,'.')
from engine import State
for tag in ('pr52','star'):
    fs=sorted(glob.glob(f'blocks_{tag}/block_*.npz'))
    z=np.load(fs[-1]); x=z['x'].reshape(-1,42)[:24]; e0=z['eloc'].reshape(-1)[:24]
    S=State(tag)
    r={h:S.local(x,h=h)['eloc'] for h in (3e-4,1e-4,5e-5)}
    print(tag, 'max|h3e-4 - h1e-4|', np.abs(r[3e-4]-r[1e-4]).max(), 'max|5e-5 - 1e-4|', np.abs(r[5e-5]-r[1e-4]).max(), 'mean diff 3e-4-1e-4', (r[3e-4]-r[1e-4]).mean(), 'stored match', np.abs(r[1e-4]-e0).max())
