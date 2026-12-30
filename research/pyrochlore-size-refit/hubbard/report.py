import numpy as np
import json
from pathlib import Path

data=json.load(open('result25.json'))
out=['# Transfer of a local charge correction across Hubbard fillings','',
'This test freezes the [28+28 U=8 half step](https://github.com/jjoshua2/open-problems/blob/645d369c94a317e85774b6e973e240697d4b416e/research/retained-direction-large/diag-8.json) and multiplies [#421](https://github.com/quantum-many-body-leaderboard/open-problems/pull/421) by 0.987901654179859 + 0.001717528353889462 times the number of empty sites with no doubly occupied nearest neighbor. The test cell has 25+25 particles on the periodic 8×8 square. Energies are per site with t = 1, U = 8. The training parent comes from [8b175115](https://github.com/jjoshua2/open-problems/tree/8b17511536f6d3f80138b5914a6e3f09a008c558/research/hubbard-paired-response/8x8_25_8).','',
'We also fit that single term on the new cell and fit all ten local charge and spin terms using three projected updates. The penalty for displacement is 0.5. Every fitted response is a half step. Retain keeps the previous direction and reset discards it. Variance uses retained directions with an added 0.05 times the squared residual at the parent energy. The fitting and held-out populations are disjoint.','',
'## Fresh estimates','',
'Shifts in millionths per site. Negative is better. A and B are the two independent checks. Pooled errors delete whole chains. The paired diagnostic uses Hermiticity to evaluate the cross term using the parent energy. The direct column uses the unmodified ratio estimator. Both include every draw.','',
'| Response | Paired A | Paired B | Paired pooled | Direct pooled | Highest shift after deleting one chain |','|---|---|---|---|---|---|']
def fmt(a):
    return f"{1e6*a['value']:+.2f} ± {1e6*a['se']:.2f}"
for k in data['names']:
    a=data['combined'][k]
    out.append('| '+' | '.join([k]+[fmt(x['result'][k]['paired']) for x in data['stages']]+[fmt(a['paired']),fmt(a['raw_shift']),f"{a['paired']['max_delete']*1e6:+.2f}"])+' |')
p=data['combined']['frozen']['parent']
out.extend(['',f"Matched parent {p['value']:.8f} ± {p['se']:.8f}. Queued value −0.916452 ± 0.000077, listed as a short run. Retained minus reset in the ten-channel fit was {fmt(data['combined']['history_delta'])} millionths per site. No card or entry changes.",'',
'## Reproduction','',
'Run these commands from this folder in a disposable copy with the original spin folder one level above. The host loads its BLAS library from the NumPy wheel. The run uses g++ 14 and Python 3.12. Each sample is separated by two sweeps.','',
'~~~bash','set -euo pipefail','bash setup.sh','export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=8 OMP_WAIT_POLICY=PASSIVE','python draw.py 8 46125 32 256 160','bash run.sh','python report.py','~~~','',
'The [setup](setup.log) compares all 48 archived amplitudes and both local-energy paths. [Signed hop replay](hops.py) independently reconstructs the hopping signs from occupied sites between the endpoints, computes fresh host-amplitude ratios and checks every diagonal action. The [test log](tests.log) includes the largest parent-energy outlier on each seed. [Frozen coefficients](fit25.json), [estimates and influence diagnostics](result25.json) and [chain totals](chains25.npz) are provided. The array contains means by seed, chain, half, response, then parent energy, weight, raw numerator, Hermitian numerator and squared Hamiltonian image.'])
Path('README.md').write_text('\n'.join(out)+'\n')
