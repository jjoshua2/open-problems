"""Controlled sampler replay on the previously affected seed. Not an independent estimate."""
from pathlib import Path
import json
import numpy as np
from extend.rematch import run
from extend.linear import report

def summary(path):
    z=np.load(path)
    xs=z['xs']
    r=z['o'][...,1]
    counts=(r>1.e6).sum(1)
    c=int(counts.argmax())
    g=report(path)
    return dict(n=int(r.size),n_large=int(counts.sum()),counts=counts.tolist(),max_chain=c,
                max_chain_mobility=float(np.any(xs[c,1:]!=xs[c,:-1],axis=1).mean()),
                energy=g['all']['mean'],sigma=g['all']['sigma'],cpu=g['cpu'])

if __name__=='__main__':
    data={}
    for p in sorted(Path('extend').glob('kagome-*.npz')):
        seed=719493
        data[p.stem]={}
        for label,mix in [('ab05',.05),('ab00',0.)]:
            path=Path('out')/(label+'-'+p.stem+'-'+str(seed)+'.npz')
            if not path.exists():
                run(p,seed,mix,label)
            data[p.stem][label]=summary(path)
        data[p.stem]['legacy']=summary(Path('out')/('linear-'+p.stem+'-'+str(seed)+'.npz'))
    Path('extend/trap.json').write_text(json.dumps(data,allow_nan=False,indent=2)+'\n')
