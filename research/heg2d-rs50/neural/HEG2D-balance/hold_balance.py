# SPDX-License-Identifier: Apache-2.0
"""Transfer two fixed projected scales to the new compact/eight-step bridges."""
from trace_balance import *
def project(arg):
    s,i=arg
    with np.load(out/f'phys{s}.npz') as d:
        row=tuple(d[k][i:i+400] for k in ['x','u','v','e','w','log'])
    return {k:y for c in (1.,1.75) for k,y in compare(row,c) if k.endswith('t0')}

if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:
        for s in [648221,648222]:
            while not (out/f'phys{s}.npz').exists():time.sleep(2)
            time.sleep(1)
            batches=list(pool.map(project,[(s,i) for i in range(0,9600,400)]))
            d={k:np.concatenate([b[k] for b in batches]).reshape(24,400,2) for k in batches[0]}
            np.savez_compressed(out/f'hold{s}.npz',**d)
            print(s,flush=True)
