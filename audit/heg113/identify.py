"""Arbitrate selected CPU disagreements against derivatives of packaged JAX log psi.
Run in a new process. Reuse the identical probe inputs, no new training or sampling.
"""
from pathlib import Path
import sys
import hashlib
import json
import numpy as np

from precision import engine, points, sha, summary


def identify(original, patched, strict_double, data, replay, *states):
    sys.path.insert(0,str(original/'train'))
    Old = engine(original,'before')
    Fixed = engine(patched,'after')
    Strict = engine(strict_double,'strict')
    import jax
    jax.config.update('jax_enable_x64',True)
    import state
    source = json.loads(replay.read_text())
    assert sha(original/'state.py')==source['state']
    cases = {r['instance'].split('/')[1]:r for r in source['rows']}
    out = []
    for path in states:
        name = path.parent.name if path.parent.name!='heg113' else 'square_113_P_113_0_75'
        record = cases[name]
        inst = json.loads((data/(record['instance']+'.json')).read_text())
        assert sha(path)==record['weights']
        p = dict(np.load(path,allow_pickle=False))
        ref = Old(inst,p,'double')
        _,x = points(ref,p,inst,np.random.default_rng(record['seed']),record['n'])
        assert record['positions']==hashlib.sha256(x.tobytes()).hexdigest()
        builds = {'old':Old(inst,p,'float'),'strict':Fixed(inst,p,'float'),
                  'double':ref,'strict_double':Strict(inst,p,'double')}
        parts = {k:E.energy(p,x) for k,E in builds.items()}
        scale = 1e6/ref.n
        res = dict(instance=record['instance'],positions=record['positions'],
                   vs_strict_double={k:summary((r[0]-parts['strict_double'][0])*scale) for k,r in parts.items()})
        print(name,{k:v['max_abs'] for k,v in res['vs_strict_double'].items()},file=sys.stderr,flush=True)
        # Check an ordinary row and the worst float disagreement after the first fix.
        ids = sorted({0,int(np.argmax(abs(parts['strict'][0]-parts['double'][0])))})
        apply = state.build(inst)
        def log(x):
            return apply(p,x[None])[1][0]
        grad = jax.grad(log)
        @jax.jit
        def kin(x):
            g = grad(x)
            return log(x),-(jax.numpy.trace(jax.jacrev(grad)(x))+g@g)*0.5*scale
        checks = []
        for j in ids:
            l,t = map(float,kin(x[j]))
            check = dict(i=j,log=l,kinetic=t,delta={},log_delta={},log_run_delta={})
            for k,(_,logs,_,lap,g) in parts.items():
                check['log_delta'][k]=float(logs[j]-l)
                check['log_run_delta'][k]=float(builds[k].run(p,x[j:j+1])[0][0]-l)
                check['delta'][k]=float(-0.5*scale*(lap[j]+g[j])/ref.rs**2-t)
            print(name,j,check,file=sys.stderr,flush=True)
            checks.append(check)
        res['jax']=checks
        out.append(res)
        jax.clear_caches()
    print(json.dumps(dict(version=jax.__version__,rows=out),indent=2,allow_nan=False))


if __name__=='__main__':
    identify(*(Path(a).resolve() for a in sys.argv[1:]))
