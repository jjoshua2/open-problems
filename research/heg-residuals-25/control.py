"""Replay the 65,536-draw controls. Use the matching 2.4 or 2.5 environment on PYTHONPATH."""
from pathlib import Path
import hashlib
import inspect
import json
import sys
import numpy as np
import jax
jax.config.update("jax_enable_x64",True)
from qrec_verify import continuum as C, research as R

second = int(sys.argv[1])
assert second in (0,1)
entry = json.loads(Path("evidence/control.json").read_text())[str(second)]
inst = dict(instance_id="HEG2D/square_10_P_5_5_10",model="HEG2D",lattice="square",n_sites=10,
            boundary="P",params=dict(N_up=5,N_dn=5,rs=10,twist="Gamma"),rows=[])
cell = C.cell_from_instance(inst)
original = C.collect
def collect(*args,**kwargs):
    series = original(*args,**kwargs)
    for key,expected in entry["old_hashes"].items():
        actual = hashlib.sha256(series[key].tobytes()).hexdigest()
        print(key,actual,"match" if actual==expected else "different")
    return series
C.collect = collect
options = {"heg_residuals":True} if "heg_residuals" in inspect.signature(C.evaluate).parameters else {}
card = C.evaluate(inst,C.slater_model(cell),{},seed=entry["seed"],min_samples=65536,
                  n_chains=128,n_burn=2000,block=32,second=bool(second),chunk=32,**options)
print(R.VERSION, card["energy_per_site"], card["sigma_per_site"], card["status"])
