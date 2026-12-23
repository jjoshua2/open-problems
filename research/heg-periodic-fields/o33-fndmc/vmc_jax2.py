import sys, json, time
import numpy as np
from vmc_jax import *

def energy_fn(single):
    def logabs(p, x):  # x in bohr
        return single(p, x)[1]
    g = jax.grad(logabs, 1)
    lap = lambda p, x: jnp.trace(jax.jacfwd(g, 1)(p, x))
    return jax.jit(jax.vmap(logabs, (None, 0))), jax.jit(jax.vmap(g, (None, 0))), jax.jit(jax.vmap(lap, (None, 0)))

Kkin = 5e5 / gas.n / gas.r**2
def native_parts(xred):
    e, _, s, l, G, lap = details(gas, xred, cresp, np.r_[v17, np.zeros(6)])
    kn = -Kkin * (lap + (G * G).sum(1))
    return e - kn  # potential, uHa/e (same for all states)

def local_energy(fns, params, xred):
    vl, vg, vlap = fns
    xb = gas.r * xred
    G = np.asarray(vg(params, xb)); L = np.asarray(vlap(params, xb))
    kin = -0.5 * (L + (G * G).sum(1)) * 1e6 / gas.n
    return native_parts(xred) + kin, np.asarray(vl(params, xb))

def vmc(name, fns, params, seed, chains=32, burn=1200, count=500, thin=3, step=0.10):
    vl = fns[0]
    rng = np.random.default_rng(seed)
    bank = np.load('/workspace/o33_14_rs90/init_bank.npy').reshape(-1, 42)
    x = bank[rng.choice(len(bank), chains, replace=False)].copy()
    lp = np.array(vl(params, gas.r * x))
    acc = 0; tot = 0; Es = []; t0 = time.time()
    for it in range(burn + count * thin):
        y = x + step * rng.normal(size=x.shape)
        lq = np.asarray(vl(params, gas.r * y))
        a = np.log(rng.random(chains)) < 2 * (lq - lp)
        x[a] = y[a]; lp[a] = lq[a]
        if it >= burn:
            acc += a.mean(); tot += 1
            if (it - burn) % thin == 0:
                Es.append(local_energy(fns, params, x)[0])
    Es = np.array(Es); m = Es.mean(1)  # mean over chains per snapshot? use chain means
    mc = Es.mean(0)
    res = dict(name=name, seed=seed, chains=chains, count=count, mean=float(Es.mean()), se=float(mc.std(ddof=1)/np.sqrt(chains)), acc=acc/tot, secs=time.time()-t0)
    print(res, flush=True)
    np.save(f'/workspace/o33_14_rs90/vmc_{name}_{seed}.npy', Es)
    return res

if __name__ == '__main__':
    allp = dict(np.load(ROOT + 'modes/all-14_90.npz'))
    bp = dict(np.load('/workspace/o33_14_rs90/beyond/params.npz'))
    bank = np.load('/workspace/o33_14_rs90/init_bank.npy').reshape(-1, 42)[:128]
    fm = energy_fn(modes_mod.make(inst, jnp))
    ej, _ = local_energy(fm, allp, bank)
    e, *_ = details(gas, bank, allp['field'], allp['node'])
    print('energy check all23 jax vs native', np.abs(ej - e).max(), flush=True)
    which = sys.argv[1]
    seed = int(sys.argv[2])
    if which == 'all23':
        vmc('all23', fm, allp, seed)
    elif which == 'beyond':
        fb = energy_fn(beyond.make(inst, jnp))
        vmc('beyond', fb, bp, seed)
    elif which == 'paired17':
        p17 = dict(np.load(ROOT + 'nodes/response-14_90.npz'))
        p17 = dict(base=p17['base'], field=p17['field'], node=np.r_[p17['node'], np.zeros(6)])
        vmc('paired17', fm, p17, seed)
