"""Evaluate the new optional profile on actual archived full trajectories."""
from pathlib import Path
import json
import sys
import time
import numpy as np
from qrec_verify import continuum as C
from qrec_verify.heg_bands import BandProbe


def test(seed):
    pr = seed//10000
    inst = json.loads(Path(f'{pr}/instance.json').read_text())
    z = np.load(f'{pr}/{seed}.npz')
    x,y = z['x'],z['e']
    cell = C.cell_from_instance(inst)
    start = time.process_time()
    probe = BandProbe(cell)
    for j in range(0,x.shape[1],32):
        probe.add(x[:,j:j+32],y[:,j:j+32])
    report = probe.report()
    report.update(seed=seed,cpu_seconds=time.process_time()-start,positions=int(y.size))
    Path(f'followup/evidence/profile-{seed}.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    values = {name:[round(q[p]/q[p+'_chain_se'],2) for p in ('train','test')]
              for name,q in report['gradients'].items() if name in
              ('charge_h7','triad_19_17_25_26','opposite_h5','same_h5','cubic_charge_466','cubic_charge_888')}
    print(seed,round(report['cpu_seconds'],2),values,flush=True)


if __name__=='__main__':
    for arg in sys.argv[1:]:
        test(int(arg))
