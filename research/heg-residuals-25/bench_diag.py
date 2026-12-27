"""Time just the diagnostics on the real cross-check arrays. No new kinetic evaluations."""
import json, time
from pathlib import Path
import numpy as np
from qrec_verify import continuum as C, heg_diagnostics as D

result = {}
for pr, seed in [(39,390251),(51,510253)]:
    d = Path(str(pr))
    cell = C.cell_from_instance(json.loads((d/"instance.json").read_text()))
    with np.load(d/f"{seed}.npz") as z:
        cols = np.linspace(0,z['e'].shape[1]-1,32).astype(int)
        ser = dict(compression_samples=z['x'][:,cols],compression_logabs=z['logabs'][:,cols,None],
                   compression_t_lap=z['t'][:,cols,None],compression_e=z['e'][:,cols,None])
    with np.load(d/f"{seed}-cross.npz") as ref:
        captured = dict(fresh=ref['revrev'],independent=ref['fdpsi'])
    rows = {}
    for opt,reps in [(False,25),(True,5)]:
        ts = []
        for _ in range(reps+1):
            start = time.process_time()
            res = D.diagnose(cell,ser,captured,("revrev","fdpsi"),4,residuals=opt)
            ts.append(time.process_time()-start)
            assert not res['kinetic']['alerts']
            if opt:
                assert "models" in res["residuals"]
        rows['optional' if opt else 'default'] = dict(repetitions=reps,median_cpu_ms=float(1000*np.median(ts[1:])))
    result[pr] = rows
print(result)
Path("bench-diag.json").write_text(json.dumps(result,indent=2)+"\n")
