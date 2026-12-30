"""Save six source MPS states. No target energies or parameters enter these files."""
from pathlib import Path
import sys, numpy as np
code=Path('pairs.py').read_text().split("for b in ['ccpvqz'")[0]
states={}
for atoms in (30,50):
    for r in (2,2.4,2.8):
        sys.argv=['pairs.py',str(atoms),str(r)]
        d={}
        exec(compile(code,'pairs.py','exec'),d)
        for name in ('L','x','e0'):
            states[f'{atoms}_{r}_{name}']=d[name]
np.savez_compressed('sources.npz',**states)
