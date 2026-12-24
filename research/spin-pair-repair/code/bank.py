"""Sample |psi|^2 of a packaged state with Claude's core.sample (position moves + up-down swaps)."""
import sys, os, numpy as np, core
name = sys.argv[1]; kw = dict(a.split('=') for a in sys.argv[2:])
tag = kw.pop('tag', '')
pf = kw.pop('pfile', None); sf = kw.pop('sfile', None)
kw = {k: int(v) for k, v in kw.items()}
inst, X, L = core.sample(name, pfile=pf, sfile=sf, **kw)
os.makedirs('../banks', exist_ok=True)
np.savez_compressed(f'../banks/{name}{tag}.npz', x=X.astype(np.float32), l=L)
print('saved', X.shape, flush=True)
