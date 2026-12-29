"""Check a fixed crystal on identical positions before interpreting a sampler mean."""
import json
import sys
from types import SimpleNamespace

import jax
import numpy as np

jax.config.update("jax_enable_x64", True)
from train import Engine, load
import state
from qrec_verify import continuum as C

s, inst, _ = load(sys.argv[1])
p = dict(np.load(sys.argv[2], allow_pickle=False))
e = Engine(inst, p, 'double')
cell = C.cell_from_instance(inst)
ewald = C.Ewald.build(cell.A)
model = SimpleNamespace(apply=state.build(inst))
x = s['x'][:8]
energy, l, sign, lap, g = e.energy(p, x)
f = Engine(inst, p, 'float')
ef, lf, sf, lapf, gf = f.energy(p, x)
table = dict(positions=len(x), double_uHa_e=(energy*1e6/e.n).tolist(),
             float_uHa_e=(ef*1e6/e.n).tolist(), float_log_gap=float(max(abs(lf-l))),
             float_sign_mismatches=int(sum(sf!=sign)), max_grad2_gap=float(max(abs(gf-g))),
             max_laplacian_gap=float(max(abs(lapf-lap))), jax=jax.__version__)
print(json.dumps(table),file=sys.stderr,flush=True)
apply = jax.jit(model.apply)
sa, la = map(np.asarray,apply(p,x))
table['log_gap'] = float(max(abs(l-la)))
table['sign_mismatches'] = int(sum(sa!=sign))
print(table['log_gap'], table['sign_mismatches'], file=sys.stderr,flush=True)
for method in ('fdpsi','revrev'):
    parts = jax.jit(C.local_energy_parts_fn(model,p,cell,ewald,method))
    rows = []
    for j in (0,1):
        a, b, c = (np.asarray(q)[0] for q in parts(x[j:j+1]))
        rows.append(dict(energy=float(a.real), gap_Ha=float(abs(a-energy[j])),
                         kinetic_gap_Ha=float(abs(b+(lap[j]+g[j])/(2*e.rs**2))),
                         gradient_gap_Ha=float(abs(c-g[j]/(2*e.rs**2)))))
        print(method,rows[-1],file=sys.stderr,flush=True)
    table[method] = rows
print(json.dumps(table,indent=2,allow_nan=False))
