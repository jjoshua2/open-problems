"""Independent JAX log-amplitude test on inputs of the rounds-spin scan."""
import hashlib
import json
from pathlib import Path
import sys
import numpy as np

from precision import engine, points, sha, summary


def main(original, patched, data, replay):
    Old = engine(original,'before')
    Fixed = engine(patched,'after')
    import jax
    jax.config.update('jax_enable_x64',True)
    import state
    source = json.loads(replay.read_text())
    assert sha(original/'state.py')==source['state']
    out = []
    for record in source['rows']:
        name = record['instance'].split('/')[1]
        if name not in ('fcc_136_P_85_51_30','fcc_181_P_181_0_50'):
            continue
        path = original/'states'/name/'params.npz'
        inst = json.loads((data/(record['instance']+'.json')).read_text())
        assert sha(path)==record['weights']
        p = dict(np.load(path,allow_pickle=False))
        ref = Old(inst,p,'double')
        _,x = points(ref,p,inst,np.random.default_rng(record['seed']),record['n'])
        assert record['positions']==hashlib.sha256(x.tobytes()).hexdigest()
        jsg,jl = map(np.asarray,jax.jit(state.build(inst))(p,x))
        assert np.isfinite(jl).all() and (abs(jsg)==1).all()
        result=dict(instance=record['instance'],positions=record['positions'])
        for key,E in [('double',ref),('old',Old(inst,p,'float')),('strict',Fixed(inst,p,'float'))]:
            l,s,*_=E.run(p,x)
            result[key]=dict(log=summary(l-jl),relative_max=float(np.ptp(l-jl)),sign_errors=int(sum(jsg!=s)))
        print(name,[result[k]['relative_max'] for k in ('double','old','strict')],flush=True,file=sys.stderr)
        out.append(result)
        jax.clear_caches()
    assert len(out)==2
    print(json.dumps(dict(version=jax.__version__,rows=out),indent=2,allow_nan=False))


if __name__=='__main__':
    main(*(Path(a).resolve() for a in sys.argv[1:]))
