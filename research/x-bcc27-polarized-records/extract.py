import sys, numpy as np, jax, jax.numpy as jnp, os
import bcc27 as b
from jax.flatten_util import ravel_pytree
src=sys.argv[1]; outdir=sys.argv[2]; idx=[int(i) for i in sys.argv[3].split(',')]
z=np.load(src, allow_pickle=True); rs=float(z['rs']); crystal=bool(z['crystal'])
C=b.Cell(rs); P0=b.init(C, crystal)
_, unravel = ravel_pytree({k: jnp.asarray(v, float) for k, v in P0.items()})
it=z['iterates']; print('n iterates', len(it), 'rs', rs, 'crystal', crystal)
os.makedirs(outdir, exist_ok=True)
for i in idx:
    th = it[i] if i < len(it) else z['th']
    P = unravel(jnp.asarray(th))
    fn = os.path.join(outdir, f"{os.path.basename(src)[:-4]}_it{i}.npz")
    np.savez(fn, rs=rs, **{k: np.asarray(v) for k, v in P.items()})
    print(fn, 'tb max', max(float(np.max(np.abs(P[k]))) for k in ('fs','f0','fv','ft')), 'la' , float(P['la']) if 'la' in P else None)
