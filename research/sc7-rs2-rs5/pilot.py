"""Timing and local-energy parity pilot for both HEG samplers. usage: pilot.py entrydir rs state.txt dump.bin
Diagnostic only, no score."""
import os, sys, time, json, numpy as np
sys.path.insert(0, os.environ['INDEX'] + '/verifier')
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
from qrec_verify import continuum as CT, external as EX
from qrec_verify.molecule import kinetic_methods
d, rs, txt, dump = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4]
inst = json.load(open(d + '/instance.json'))
L = EX.load_state('jax:' + d + '/state.py:build', d + '/params.npz', inst)
m, v = L.model, L.variables
cell = CT.cell_from_instance(inst); ew = CT.Ewald.build(cell.A)
a = np.fromfile(dump).reshape(-1, 25); x = a[:, :21] * rs
lp = jax.jit(CT.logpsi_fn(m, v))
X = jnp.asarray(np.concatenate([x] * (1 + 128 // len(x)))[:128])
lp(X).block_until_ready(); t = time.perf_counter()
for _ in range(100): lp(X).block_until_ready()
mv = (time.perf_counter() - t) / 100
out = dict(move_s=mv)
for second in (False, True):
    meth = kinetic_methods(m, second)[0]
    f = jax.jit(CT.local_energy_parts_fn(m, v, cell, ew, meth))
    for ch in (8, 16, 64):
        y = X[:ch]; f(y)[0].block_until_ready(); t = time.perf_counter(); n = 0
        while time.perf_counter() - t < 5: f(y)[0].block_until_ready(); n += ch
        out[f'{meth}_c{ch}_s'] = (time.perf_counter() - t) / n
    e = np.concatenate([np.real(np.asarray(f(jnp.asarray(x[i:i+16]))[0])) for i in range(0, len(x), 16)])
    de = e - a[:, 21]
    out[f'{meth}_vs_engine_median'] = float(np.median(np.abs(de))); out[f'{meth}_vs_engine_max'] = float(np.abs(de).max())
    out[f'{meth}_vs_engine_mean'] = float(de.mean())
print(json.dumps(out, indent=1))
