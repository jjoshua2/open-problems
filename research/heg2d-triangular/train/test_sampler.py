"""python test_sampler.py TRAINING.npz : moves by the engine against those of JAX, from the same walkers"""

from vmc import *

s = dict(np.load(sys.argv[1], allow_pickle=True))
c = make_cfg(**json.loads(str(s['cfg'])))
p = {k[2:]: np.asarray(v, float) for k, v in s.items() if k.startswith('p_')}
keys = sorted(p)
eng = Engine(c, p)
A, B = Runner(c, keys), Runner(c, keys, eng)
x0 = s['x'][:2048]
mc = float(s['mc'])
key = jax.random.PRNGKey(5)
for name, R in (('engine', B), ('JAX', A)):
    x, t, acc, e = x0.copy(), time.time(), [], []
    for i in range(int(sys.argv[2])):
        key, k = jax.random.split(key)
        x, a = R.sample(p, x, k, mc, 12)
        acc.append(a)
        if i % 2:
            e.append(eng.energy(p, x)[0] / c.n * 1e6)
    e = np.array(e)
    e = np.clip(e, np.median(e) - 5 * np.abs(e - np.median(e)).mean(), np.median(e) + 5 * np.abs(e - np.median(e)).mean())
    m = e.mean(0)
    print(
        '%-7s acceptance %.4f +- %.4f energy %.2f +- %.2f spread %.1f time %.1f s'
        % (name, np.mean(acc), np.std(acc) / len(acc) ** 0.5, m.mean(), m.std() / len(m) ** 0.5, e.std(), time.time() - t),
        flush=True,
    )
