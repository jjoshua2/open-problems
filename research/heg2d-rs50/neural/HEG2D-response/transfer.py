# SPDX-License-Identifier: Apache-2.0
"""Post hoc fixed-form contrasts on existing midpoint samples. No new tuning."""
from pathscan import case, densities, evaluate, gain, save, solve, spectral, stats
from candidate import long
import numpy as np

def contrast(label):
    _,short,b=case(label,1)
    _,extended,_=case(label,3)
    cut=len(b)//2
    def trial(row,a):
        return stats(evaluate(tuple(x[cut:] for x in row),a))
    def pilot(row):
        return solve(tuple(x[:cut] for x in row))
    m=trial(extended,long)
    controls=dict(spectral8=trial(short,spectral),doubled=trial(extended,spectral),
                  response8=trial(short,pilot(short)),response16=trial(extended,pilot(extended)),
                  start=stats(b[cut:]))
    effects={k:gain(controls["response16"],controls[k]) for k in ["response8","doubled","start"]}
    print(label,"adaptive16 vs adaptive8, old16 and start",np.round(list(effects.values()),2).tolist())
    out=dict(adaptive16=effects,ess=m[3],chain=m[5],versus={k:gain(m,v) for k,v in controls.items()},
             controls={k:dict(ess=v[3],chain=v[5]) for k,v in controls.items()})
    print(label,round(m[3],3),{k:np.round(v,2).tolist() for k,v in out['versus'].items()})
    return out

if __name__=='__main__':
    save('transfer.json',{f'n{rs}_{s}':contrast(f'n{rs}_{s}') for rs in densities for s in [.5,1.]})
