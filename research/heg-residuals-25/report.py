"""Reproduce 2.5 diagnostics on fixed positions. No scorer card or record claim."""
import json, sys, time
import numpy as np
from pathlib import Path
from qrec_verify import continuum as C, heg_diagnostics as D
from qrec_verify import molecule as M

pr, seed = sys.argv[1:3]
d = Path(pr)
cell = C.cell_from_instance(json.loads((d/"instance.json").read_text()))
z = np.load(d/(seed+".npz"))
x, e = z["x"], z["e"]
cols = np.unique(np.linspace(0, x.shape[1]-1, min(32,x.shape[1])).astype(int))
def series(key):
    return z[key][:,cols,...,None]
ser = dict(compression_samples=x[:, cols], compression_logabs=series("logabs"),
           compression_t_lap=series("t"), compression_e=series("e"))
t0 = time.perf_counter()
file = d/(seed+"-cross.npz")
if file.exists():
    ref = dict(np.load(file))
    paths = dict(fresh=ref.pop("revrev"), independent=ref.pop("fdpsi"))
    methods = ("revrev","fdpsi")
    out = D.diagnose(cell, ser, paths, methods, 4, residuals=True)
    out["isolated_checks"] = {k:float(v) for k,v in ref.items()}
    assert max(out["isolated_checks"][k] for k in ("logabs_error", "phase_error", "revrev_max_T", "revrev_max_E")) < 1e-8
    errors = out['kinetic']['comparisons']
    print(out['kinetic']['alerts'], {k:v['rms'] for k,v in errors.items()})
    assert not out['kinetic']['alerts']
else:
    out = dict(residuals=D.residual_report(cell, x[:,cols], e[:,cols]))
print("elapsed",time.perf_counter()-t0, "seed", seed)
print(out['residuals']['models'])
print("train, test", {k:[round(u,3) for u in v.values()] for k,v in out['residuals']['gradients'].items()})
out.update(evidence="diagnostic screen only", seed=int(seed), n_chains=len(x), draws=x.shape[1],
           burn=int(z["burn"]), acceptance=float(z["acc"]), step=float(z["step"]))
Path(seed+".json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
