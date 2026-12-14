import sys, json, time, os
import os
sys.path.insert(0, os.environ.get('QMBL_VERIFIER', '../verifier')); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, jax, jax.numpy as jnp, netket as nk, optax, flax
from qrec_verify.hamiltonians import j1j2
from model import build_model
J2 = float(sys.argv[1]) if len(sys.argv) > 1 else 0.35
iters = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
tag = sys.argv[3] if len(sys.argv) > 3 else 'run'
hi, H, g = j1j2(6, 6, J2)
model = build_model()
sa = nk.sampler.MetropolisExchange(hi, graph=g, n_chains=512, d_max=2)
vs = nk.vqs.MCState(sa, model, n_samples=4096, n_discard_per_chain=16, seed=1, sampler_seed=2)
print('params', vs.n_parameters, flush=True)
sched = optax.linear_schedule(0.02, 0.005, iters)
opt = nk.optimizer.Sgd(learning_rate=sched)
sr = nk.optimizer.SR(diag_shift=optax.linear_schedule(1e-2, 1e-4, iters), holomorphic=True)
gs = nk.VMC(H, opt, variational_state=vs, preconditioner=sr)
out = f'./{tag}'
t0 = time.time()
def cb(step, log, driver):
    if step % 20 == 0:
        e = driver.state.expectation(H) if False else log['Energy']
        print(step, f"{float(e.mean.real)/144:.6f} +- {float(e.error_of_mean)/144:.1e} var {float(e.variance)/144**2:.2e} {time.time()-t0:.0f}s", flush=True)
    if step % 200 == 0:
        open(out + '.msgpack', 'wb').write(flax.serialization.to_bytes(driver.state.variables))
    return True
gs.run(n_iter=iters, callback=cb, out=None)
open(out + '.msgpack', 'wb').write(flax.serialization.to_bytes(vs.variables))
vs.n_samples = 65536
E = vs.expect(H)
print('FINAL', json.dumps(dict(E_per_site=float(E.mean.real)/144, err=float(E.error_of_mean)/144, var=float(E.variance))), flush=True)
