"""Small, matched benchmark of packaged logpsi in a loop, as in burn-in."""
import json
import sys
from pathlib import Path
from time import perf_counter,process_time
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import numpy as np
from qrec_verify import continuum as C, external as EX
module = Path(sys.argv[1]).resolve()
inst = json.loads(Path("39/qmbl.json").read_text())
z = np.load("39/390253.npz")
x = z["x"][:16,:64].transpose(1,0,2)
state = EX.load_state(f"jax:{module}:build",str(Path("39/params.npz").resolve()),inst)
try:
    lp = C.logpsi_fn(state.model,state.variables)
    @jax.jit
    def evaluate(draws):
        return jax.lax.map(lp,draws)
    data = jnp.asarray(x)
    res = np.asarray(evaluate(data))
    np.testing.assert_allclose(np.exp(1j*res.imag),z['sign'][:16,:64].T,atol=1e-12)
    elapsed=[]
    for _ in range(5):
        start=perf_counter(),process_time()
        res=np.asarray(evaluate(data))
        elapsed.append([perf_counter()-start[0],process_time()-start[1]])
    assert np.isfinite(res).all()
    np.save(module.stem+"-log.npy",res)
    out = dict(module=module.name,number_of_batches=64,batch_size=16,seconds=elapsed,
               median_wall=float(np.median(elapsed,axis=0)[0]),median_cpu=float(np.median(elapsed,axis=0)[1]))
    print(out,flush=True)
    Path(module.stem+"-export.json").write_text(json.dumps(out,indent=2)+"\n")
finally:
    state.close()
