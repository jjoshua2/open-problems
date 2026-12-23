"""VMC energies (uHa/e) of 14/90 trial states with a JAX Metropolis walk in |psi|^2.
States: modes 23-parameter all-14_90 (native-equivalent JAX), beyond-modes PR entry (d3c82a7e)."""
import sys, json, time, importlib.util
import numpy as np
sys.path.insert(0, 'modes')
import jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp

ROOT = '/workspace/o33_14_rs90/wt/research/heg-periodic-fields/'
inst = dict(model='HEG3D', lattice='sc', params=dict(N_up=7, N_dn=7, rs=90))
def load(path, name):
    sp = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
    return m
modes_mod = load(ROOT + 'modes/state.py', 'modes_state')
beyond = load('/workspace/o33_14_rs90/beyond_state.py', 'beyond_state')

def make_eval(single):
    def logabs(p, x):
        return single(p, x)[1]
    g = jax.grad(logabs, 1)
    def lap(p, x):
        return jnp.trace(jax.jacfwd(g, 1)(p, x))
    vl = jax.vmap(logabs, (None, 0)); vg = jax.vmap(g, (None, 0)); vlap = jax.vmap(lap, (None, 0))
    return jax.jit(vl), jax.jit(vg), jax.jit(vlap)

# Ewald potential for 3D, copied convention: use native details for potential check instead.
sys.path.insert(0, ROOT); import os
os.chdir(ROOT)
from verify import *
gas, v17, cresp = source('14_90')

def potential_native(x):
    e, Vp, s, l, G, lap = details(gas, x, cresp, np.r_[v17, np.zeros(6)])
    return Vp  # potential in uHa/e

def run(name, single, params, seed, chains=32, burn=1500, count=600, thin=4, step=0.12):
    vl, vg, vlap = make_eval(single)
    rng = np.random.default_rng(seed)
    bank = np.load('/workspace/o33_14_rs90/init_bank.npy').reshape(-1, 42)
    x = bank[rng.choice(len(bank), chains, replace=False)].copy()
    lp = np.asarray(vl(params, x))
    acc = 0; tot = 0
    Es = []; K1 = []; K2 = []; sgns = []
    t0 = time.time()
    for it in range(burn + count * thin):
        y = x + step * rng.normal(size=x.shape)
        lq = np.asarray(vl(params, y))
        a = np.log(rng.random(chains)) < 2 * (lq - lp)
        x[a] = y[a]; lp[a] = lq[a]
        if it >= burn:
            acc += a.mean(); tot += 1
            if (it - burn) % thin == 0:
                G = np.asarray(vg(params, x)); L = np.asarray(vlap(params, x))
                Vp = potential_native(x)
                Kkin = 5e5 / gas.n / gas.r**2
                # coordinates: native uses reduced units? check via comparison below
                e = Vp - Kkin * (L + (G * G).sum(1))
                Es.append(e)
    Es = np.array(Es)  # (count, chains)
    m = Es.mean(0)
    res = dict(name=name, seed=seed, chains=chains, count=count, mean=float(Es.mean()), se=float(m.std(ddof=1)/np.sqrt(chains)), acc=acc/tot, secs=time.time()-t0)
    print(res, flush=True)
    return res, Es

if __name__ == '__main__':
    allp = dict(np.load(ROOT + 'modes/all-14_90.npz'))
    bp = dict(np.load('/workspace/o33_14_rs90/beyond/params.npz'))
    fm = make(inst_unused) if False else None
    out = {}
    # native check on bank
    bank = np.load('/workspace/o33_14_rs90/init_bank.npy').reshape(-1, 42)[:64]
    sm = modes_mod.make(inst, jnp)
    lm = np.asarray(jax.jit(jax.vmap(lambda x: sm(allp, gas.r * x)[1]))(bank))
    e, Vp, s, l, G, lap = details(gas, bank, allp['field'], allp['node'])
    print('log check modes jax vs native', np.abs(lm - l).max())
    sb = beyond.make(inst, jnp)
    lb = np.asarray(jax.jit(jax.vmap(lambda x: sb(bp, gas.r * x)[1]))(bank))
    bp0 = dict(bp); bp0['node_ext'] = np.zeros(6); bp0['bisp'] = np.zeros(28)
    lb0 = np.asarray(jax.jit(jax.vmap(lambda x: sb(bp0, gas.r * x)[1]))(bank))
    e2, _, _, l2, _, _ = details(gas, bank, bp['field'], bp['node'])
    print('beyond with ext=bisp=0 vs native modes', np.abs(lb0 - l2).max(), 'beyond vs zero-ext', np.abs(lb - lb0).max())
