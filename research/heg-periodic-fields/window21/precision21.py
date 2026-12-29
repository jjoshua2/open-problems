# SPDX-License-Identifier: Apache-2.0
"""Audit training and sampling builds against the packaged state, fixed inputs."""
import importlib.util
from pathlib import Path
import hashlib
import json
import subprocess
import sys
import numpy as np

DST=Path('window21/data')
TMP=Path('work/window21')
SRC=TMP/'rounds'
SEED=2026122921
N=21
RS=30
L=np.sqrt(np.pi*N)

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def load(p,name):
    spec=importlib.util.spec_from_file_location(name,p)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def starts(rng,n):
    assert n%4==0
    m=n//4
    grid=np.indices((5,5)).reshape(2,-1).T*(L/5)
    a=np.array([rng.permutation(grid)[:N] for _ in range(m)])
    z=np.empty((n,N,2))
    z[::4]=rng.uniform(0,L,(m,N,2))
    z[1::4]=L/2+.83*rng.normal(size=(m,N,2))
    z[2::4]=a+.19*rng.normal(size=(m,N,2))
    z[3::4]=np.repeat(a[:,:3],7,axis=1)+.41*rng.normal(size=(m,N,2))
    return z%L

def prepare():
    from base21 import bank
    x=starts(np.random.default_rng(SEED),48)
    y=bank('stardraw2')[0][::4,7]
    return (RS*np.concatenate([x,y])).reshape(64,42)

def compute(key):
    from base21 import Parent,compact
    s=Parent(key)
    x=prepare()
    info=dict(source=sha(SRC/'state.py'),checkpoint=sha(s.file),seed=SEED,
             compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0])
    v=dict(x=x)
    for d,k in [(SRC/'train','main'),(TMP/'strict','strict')]:
        e=s.model if k=='main' else load(d/'engine.py','strict').Engine(s.model.instance,s.p,'double')
        a,b,_,_=e.run(s.p,x,0)
        l,sign,g,_=e.run(s.p,x,1)
        h,val,phase,lap,g2=e.energy(s.p,x)
        assert np.all(b==sign) and np.all(phase==sign)
        v[k]=np.c_[a,l,val,sign,-5.e5/(N*RS**2)*(lap+g2),5.e5*g2/(N*RS**2),1.e6*h/N,g]
        opts=(d/'engine.py').read_text().split("flags = '")[1].split("'")[0]
        assert 'fast-math' not in opts
        info[k]=dict(cpp=sha(d/'engine.cpp'),python=sha(d/'engine.py'),binary=sha(d/'libgas2d.so'),
                     flags=opts+' -DDIM=2 -DREAL=double')
    dst=TMP/(key+'-probe.npz')
    with dst.open('xb') as f:
        np.savez(f,**v,meta=json.dumps(info))

def compare(keys):
    import jax
    import jax.numpy as jnp
    jax.config.update('jax_enable_x64',True)
    assert jax.default_backend()=='cpu'
    state=SRC/'state.py'
    assert sha(state)=='8d602d4816f8b2308fe59c22498ffa5387d4fdf74c936110ad66d91e07df4c3c'
    f=load(state,'reference').build(json.loads((DST/'instance30.json').read_text()))
    @jax.jit
    def exact(w,x):
        def func(v):
            return f(w,v[None])[1][0]
        sign,log=f(w,x[None])
        g=jax.grad(func)(x)
        norm=5.e5/N*jnp.vdot(g,g)
        return sign[0],log[0],-5.e5/N*jnp.trace(jax.hessian(func)(x))-norm,norm,g
    for key in keys:
        p=DST/(key+'.npz')
        file=TMP/(key+'-probe.npz')
        with np.load(file,allow_pickle=False) as z,np.load(p,allow_pickle=False) as a:
            record=json.loads(z['meta'].item())
            assert record['checkpoint']==sha(p) and record['source']==sha(state)
            w={k:jnp.asarray(a[k]) for k in a}
            s,l,t,g2,g=[np.asarray(r) for r in zip(*(exact(w,x) for x in z['x']))]
            assert t.dtype==g.dtype==np.float64 and np.isfinite(t).all()
            record.update(jax=jax.__version__,probe_sha256=sha(file),
                        inputs=hashlib.sha256(z['x'].tobytes()).hexdigest())
            for k in ('main','strict'):
                y=z[k]
                d=y[:,:3]-l[:,None]
                diff=y[:,4]-t
                each=dict(signMismatch=(s!=y[:,3]).astype(int),log0=d[:,0],log1=d[:,1],logEnergy=d[:,2],
                          gradMax=abs(y[:,7:]-g).max(axis=1),kinetic=diff,tGrad=y[:,5]-g2,
                          referenceKinetic=t,referenceLog=l)
                tab={}
                for label,idx in [('uniform',slice(0,48,4)),('squeezed',slice(1,48,4)),
                                  ('grid',slice(2,48,4)),('clusters',slice(3,48,4)),('direct',slice(48,None))]:
                    tab[label]={k:float(np.max(abs(v[idx]))) for k,v in each.items()}
                full=dict(maxRelativeLog=float(np.max(np.ptp(d,axis=0))),
                          signs=int(each['signMismatch'].sum()),maxGradient=float(each['gradMax'].max()),
                          kineticBias=float(diff.mean()),maxKinetic=float(abs(diff).max()),
                          relativeT=float(np.max(abs(diff)/(1+abs(t)))))
                full['passed']=bool(full['maxRelativeLog']<1.e-7 and not full['signs'] and
                    full['maxGradient']<1.e-6 and full['maxKinetic']<.01)
                record[k].update(summary=full,groups=tab,perRow={u:v.tolist() for u,v in each.items()})
                print(key,k,full,flush=True)
            record['nativeDifference']=dict(maxEnergy=float(abs(z['main'][:,6]-z['strict'][:,6]).max()),
                maxPotential=float(abs((z['main'][:,6]-z['main'][:,4])-(z['strict'][:,6]-z['strict'][:,4])).max()))
        with (DST/(key+'build.json')).open('x') as f0:
            json.dump(record,f0,allow_nan=False)
            f0.write('\n')

if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='compare':
        compare(sys.argv[2:])
    else:
        assert sys.argv[1]=='prepare'
        for key in sys.argv[2:]:
            compute(key)
