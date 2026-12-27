"""Benchmark concurrent exact evaluations with concurrent workers on one CPU device. For research timings only."""
import json
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor
from time import perf_counter,process_time
import numpy as np
import jax
jax.config.update("jax_enable_x64",True)
from qrec_verify import continuum as C, external as EX

def main(name,chunk,method):
    device_count = 4
    assert jax.default_backend()=='cpu'
    jax.config.update('jax_cpu_enable_async_dispatch',False)
    pr,seed = {'square':(39,390270),'radial3':(51,510280)}[name]
    inst = json.loads(Path(f'{pr}/instance.json').read_text())
    inst['rows'] = []
    cell = C.cell_from_instance(inst)
    ewald = C.Ewald.build(cell.A)
    source = Path(f'followup/{name}.py')
    state = EX.load_state(f'jax:{source.resolve()}:build',str(Path(f'{pr}/params.npz').resolve()),inst)
    assert state.model.exported
    try:
        with np.load(f'{pr}/{seed}.npz') as z:
            x = C.spread_pick(z['x'],128)
            original_t = C.spread_pick(z['t'][...,None],128).ravel()
        print('start',device_count,chunk,method,name,flush=True)
        eloc = C.local_energy_parts_fn(state.model,state.variables,cell,ewald,method)
        serial = jax.jit(eloc)
        pool = ThreadPoolExecutor(max_workers=device_count)
        single = x.reshape(-1,chunk,42)
        def dispatch(z):
            return jax.device_get(serial(z))
        def run(kind):
            t0 = perf_counter(),process_time()
            outputs = list(pool.map(dispatch,single)) if kind=='parallel' else list(map(dispatch,single))
            elapsed = perf_counter()-t0[0],process_time()-t0[1]
            val = np.array([np.asarray(y).ravel() for y in zip(*outputs)])
            np.testing.assert_allclose(val[1],original_t,rtol=0,atol=1e-9 if method=='revrev' else 1e-5)
            return val,elapsed
        s,ts = run('serial')
        print('serial warmup',ts,flush=True)
        m,tm = run('parallel')
        print('threaded warmup',tm,'difference',abs(m-s).max(),flush=True)
        np.testing.assert_allclose(m,s,rtol=0,atol=1e-12)
        times = {'serial':[],'parallel':[]}
        for j in range(3):
            for k in (list(times) if j%2==0 else list(times)[::-1]):
                val,elapsed = run(k)
                assert val.tobytes()==s.tobytes()
                print(k,elapsed,flush=True)
                times[k].append(elapsed)
        result = dict(name=name,seed=seed,chunk=chunk,method=method,threads=device_count,
                      positions=len(x),wall_cpu_seconds=times,bytes_equal=True,
                      median={k:np.median(v,axis=0).tolist() for k,v in times.items()})
        Path(f'followup/evidence/cpu-{name}-{method}.json').write_text(json.dumps(result,indent=2)+'\n')
    finally:
        if 'pool' in locals():
            pool.shutdown()
        state.close()

if __name__=='__main__':
    main(sys.argv[1],int(sys.argv[2]),sys.argv[3])
