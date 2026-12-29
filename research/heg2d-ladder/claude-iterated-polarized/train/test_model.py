"""python test_model.py TRAINING.npz INSTANCE.json : the hand-written Laplacian against automatic differentiation, and three versions of log|psi|
(trainer, state.py, compiled) against each other, on configurations of the training file and on random ones"""

import json
import os
import sys

os.environ['XLA_FLAGS'] = '--xla_force_host_platform_device_count=1 --xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.join(HERE, '..'))
from model import *
import state

z = dict(np.load(sys.argv[1], allow_pickle=True))
p = {k[2:]: jnp.asarray(v) for k, v in z.items() if k.startswith('p_')}
c = make_cfg(**json.loads(str(z['cfg'])))
m = Model(c)
D = 2 * c.n
X = jnp.asarray(np.concatenate([z['x'][:6], np.random.default_rng(1).uniform(size=(4, D)) * c.L * c.rs]))
f = lambda x: m.logpsi(p, x)[1]
g = jax.grad(f)
auto = jax.jit(lambda x: (f(x), g(x), jnp.sum(jax.lax.map(lambda e: jax.jvp(g, (x,), (e,))[1] @ e, jnp.eye(D)))))
hand = jax.jit(lambda x: m.lap(p, x))
worst = np.zeros(3)
for x in X:
    a, b = auto(x), hand(x)
    b = b[0], b[1] / c.rs, b[2] / c.rs**2
    worst = np.maximum(worst, [float(jnp.abs(u - v).max() / jnp.abs(u).max()) for u, v in zip(a, b)])
print('hand-written against automatic, largest relative difference: value %.1e, gradient %.1e, Laplacian %.1e' % tuple(worst))
one = jax.jit(jax.vmap(lambda x: m.logpsi(p, x)))(X)
two = state.build(json.load(open(sys.argv[2])))(p, X)
print('state.py: largest difference %.1e, signs equal: %s' % (jnp.abs(one[1] - two[1]).max(), bool((one[0] == two[0]).all())))
if os.path.exists(os.path.join(HERE, 'libpsi.so')):
    from cpsi import Psi

    three = Psi(c, {k: np.asarray(v) for k, v in p.items()}, 1)(np.asarray(X))
    print('compiled: largest difference %.1e, signs equal: %s' % (np.abs(np.asarray(one[1]) - three[1]).max(), bool((np.asarray(one[0]) == three[0]).all())))
