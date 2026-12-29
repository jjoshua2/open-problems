"""python export.py TRAINING.npz PARAMS.npz [average] : weights for state.py, checked against the trainer's own function (INST: instance.json)"""

import os, sys

sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from vmc import *
import state

s = dict(np.load(sys.argv[1], allow_pickle=True))
c = make_cfg(**json.loads(str(s['cfg'])))
p = {k[2:]: np.asarray(v) for k, v in s.items() if k.startswith('p_')}
if len(sys.argv) > 3:
    p = unflat(s['avg'], p, [str(k) for k in s['keys']])
np.savez(sys.argv[2], **p)
f = state.build(json.load(open(__import__('os').environ['INST'])))
x = jnp.asarray(s['x'][:16])
a = f(p, x)
if 'gk' in p:  # a crystal, which only the compiled engine knows
    b = Engine(c, p, 'double').run(p, x, 0)[1::-1]
else:
    m = Model(c)
    b = jax.vmap(lambda y: m.logpsi(p, y))(x)
print('parity', jnp.abs(a[1] - b[1]).max(), bool((a[0] == b[0]).all()))
