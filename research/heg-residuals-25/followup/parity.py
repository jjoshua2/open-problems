"""Recompute both full Slater controls, toggling optional analysis on the same seeds."""
from pathlib import Path
import json,hashlib,sys
import numpy as np
import jax
jax.config.update("jax_enable_x64",True)
from qrec_verify import continuum as C, research as R

def verify(second, workers=None):
    reference = json.loads(Path('evidence/control.json').read_text())[str(second)]
    inst = dict(instance_id="HEG2D/square_10_P_5_5_10",model="HEG2D",lattice="square",n_sites=10,
                boundary="P",params=dict(N_up=5,N_dn=5,rs=10,twist="Gamma"),rows=[])
    cell = C.cell_from_instance(inst)
    original = C.collect
    arrays = []
    def collect(*args,**kwargs):
        row = original(*args,**kwargs)
        arrays.append({k:hashlib.sha256(v.tobytes()).hexdigest() for k,v in row.items()
                       if isinstance(v,np.ndarray)})
        return row
    C.collect = collect
    try:
        def evaluate(flag):
            return C.evaluate(inst,C.slater_model(cell),{},seed=reference['seed'],min_samples=65536,
                              n_chains=128,n_burn=2000,block=32,second=bool(second),chunk=32,
                              heg_residuals=flag, **({"heg_workers":workers} if flag and workers else {}))
        baseline = evaluate(False)
        measured = evaluate(True)
    finally:
        C.collect = original
    assert 'bands' not in baseline['heg_diagnostics']
    bands = measured['heg_diagnostics']['bands']
    assert bands['draws_per_chain']==512
    assert arrays[0]==arrays[1]
    assert all(arrays[1][k]==v for k,v in reference['old_hashes'].items())
    fields = ('status','qualified','physics_gates','energy_per_site','sigma_per_site','n_samples','stop',
              'step_bohr','variant','n_burn','repeat_check')
    for k in fields:
        assert baseline.get(k)==measured.get(k),k
    for k in ('status','energy_per_site','sigma_per_site'):
        assert reference[k]==measured[k]
    result = {k:measured[k] for k in fields if k in measured}
    result.update(version=R.VERSION,seed=reference['seed'],same_with_and_without=True,
                  hash_match_against=reference['old'],arrays=arrays[0],bands=bands)
    stem = "control"
    if workers:
        assert measured["heg_workers"]==workers and "heg_workers" not in baseline
        result["heg_workers"] = workers
        stem = "workers"
    Path(f'followup/evidence/{stem}-{second}.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(second,len(arrays[0]),measured['energy_per_site'],measured['status'],flush=True)


if __name__=='__main__':
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("variants", type=int, choices=[0,1], nargs="+")
    p.add_argument("--workers", type=int)
    args = p.parse_args()
    if args.workers:
        jax.config.update("jax_cpu_enable_async_dispatch", False)
    for arg in args.variants:
        verify(arg, args.workers)
