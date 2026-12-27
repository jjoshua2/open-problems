"""Replay genuine cross-check vectors with artificial cancelling errors on a copy.
Only the extra step-doubled evaluations run the state here. No score is produced.
"""
import importlib.util
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
import jax
import jax.numpy as jnp
jax.config.update("jax_enable_x64",True)
from qrec_verify import continuum as C, heg_diagnostics as D, molecule as M

for pr,seed in [(39,390251),(51,510253)]:
    d = Path(str(pr))
    inst = json.loads((d/"instance.json").read_text())
    cell = C.cell_from_instance(inst)
    for item in json.loads(Path("inputs.json").read_text()):
        if item["path"] in [f"{pr}/state.py",f"{pr}/params.npz"]:
            assert hashlib.sha256(Path(item["path"]).read_bytes()).hexdigest()==item["sha256"]
    spec = importlib.util.spec_from_file_location("entry",d/"state.py")
    state = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(state)
    p = dict(np.load(d/"params.npz"))
    apply = state.build(inst)
    lp = jax.jit(lambda x:C.as_logpsi(apply(p,x)))
    z = np.load(d/f"{seed}.npz")
    ref = np.load(d/f"{seed}-cross.npz")
    pick = lambda v: C.spread_pick(v[:,np.linspace(0,v.shape[1]-1,32).astype(int)],256)
    x = pick(z["x"])
    logabs = pick(z["logabs"][...,None])[:,0]
    original = pick(z["t"][...,None])[:,0]
    # Pair each genuine position with its saved original, autodiff and finite differences.
    def replay(method):
        values = jnp.array(ref[method])
        return lambda x:(None,values,None)
    results = {}
    for amp in [0.,1.]:
        t = original.copy()+np.tile([-1,1],128)*amp*1e-6*cell.n
        gate = M.kinetic_paths(replay,x,("revrev","fdpsi"),chunk=256,sigma=1e-5,recorded=t)
        report = D.kinetic_report(cell,x,logabs,t,ref["revrev"],ref["fdpsi"],
                                  followup=lambda y:D.fd_followup(lp,y,C.fd_step(cell),4))
        assert gate["pass"] and bool(report["alerts"]) == bool(amp)
        assert report["followup"]["n"] == (8 if amp else 0)
        assert "unavailable" not in report["followup"]
        results[str(amp)] = dict(gate=gate,diagnostics=report)
        print(pr,amp,gate["pass"],report["comparisons"]["recorded_vs_fresh"]["rms"],
              report["followup"],flush=True)
    Path(f"{seed}-injection.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
