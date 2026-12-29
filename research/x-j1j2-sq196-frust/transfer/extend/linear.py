"""Direct first-order controls. Run in transfer with PYTHONPATH=.:/path/to/diagnostic-verifier."""
import json, sys, time
from pathlib import Path
import numpy as np
from analyze import group, contrast
from geometry import cell
import pair
from qrec_verify import stats

def measure(p,steps,seed):
    out=Path('out')/('linear-'+p.stem+'-'+str(seed)+'.npz')
    start=time.process_time()
    z=np.load(p)
    n,m,b,j=cell(str(z['name']))
    n*=m
    c=pair.Cell(n,b,j,z['f'])
    x=np.concatenate([z['x'][:8],c.start(8,seed)])
    assert np.all(x.sum(1)==0)
    # Untouched archived switched first-order amplitude. All draws retained.
    _,o,a,xs=c.run(x,z['oldtw'],seed,400,steps,2,full=1)
    if not np.isfinite(o).all() or not np.all(xs.sum(2)==0):
        raise ValueError('invalid stream')
    with open(out,'xb') as f:
        np.savez_compressed(f,o=o,a=a,xs=xs.astype(np.int8),seed=seed,tw=z['oldtw'],cpu=time.process_time()-start)
    return out

def report(path):
    z=np.load(path)
    n=z['xs'].shape[-1]
    e=z['o'][...,3]/n
    g=group(e,n)
    a,b=group(e[:8],n),group(e[8:],n)
    return dict(all=g,start_z=contrast(a,b),halves_z=stats.halves_z(e),minimum_acceptance=z['a'].min(),
                draws=e.size,cpu=float(z['cpu']),seed=int(z['seed']),stored=a,random=b)

if __name__=='__main__':
    if len(sys.argv)>1:
        d={p.stem:report(p) for p in sorted(Path('out').glob('linear-*.npz'))}
        print(json.dumps(d,allow_nan=False,indent=2,default=lambda x:x.item()))
    else:
        for p in sorted(Path('extend').glob('*.npz')):
            if not p.name.startswith(('pyrochlore','shuriken')): continue
            z=np.load(p)
            if 'oldtw' not in z: continue
            n=len(z['f'])
            path=measure(p,512 if n<=216 else 256 if n<=256 else 128,441735)
            d=report(path)
            print(path, d['all']['mean'],d['all']['sigma'],d['start_z'],d['cpu'],flush=True)
