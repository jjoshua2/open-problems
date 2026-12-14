"""Own measurement of the trained state (NetKet), and configurations for op_verify.py logpsi-check."""
import sys, json
import os
sys.path.insert(0, os.environ.get('QMBL_VERIFIER', '../verifier')); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, jax, jax.numpy as jnp, netket as nk, flax
from qrec_verify.hamiltonians import j1j2
from model import build_model
J2 = float(sys.argv[1]); ckpt = sys.argv[2]; out = sys.argv[3]
hi, H, g = j1j2(6, 6, J2)
model = build_model()
sa = nk.sampler.MetropolisExchange(hi, graph=g, n_chains=1024, d_max=2)
vs = nk.vqs.MCState(sa, model, n_samples=65536, n_discard_per_chain=256, seed=11, sampler_seed=12, chunk_size=2048)
vs.variables = flax.serialization.from_bytes(vs.variables, open(ckpt, 'rb').read())
E = vs.expect(H)
res = dict(J2=J2, checkpoint=ckpt, n_samples=65536, n_chains=1024, n_discard_per_chain=256,
           energy_total=float(E.mean.real), sigma_total=float(E.error_of_mean), R_hat=float(E.R_hat),
           energy_per_site=float(E.mean.real) / 144, sigma_per_site=float(E.error_of_mean) / 144,
           variance_total=float(E.variance))
print(json.dumps(res), flush=True)
x = np.asarray(vs.samples.reshape(-1, 36)[:16]).astype(np.int8)
lp = np.asarray(model.apply(vs.variables, jnp.asarray(x)))
np.savez(out + '_cfg.npz', x=x, logpsi=lp)
json.dump(res, open(out + '_measure.json', 'w'), indent=1)
