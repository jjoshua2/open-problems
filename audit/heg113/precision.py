"""Frozen CPU replay. Run rounds and rounds-spin separately, in fresh Python processes.
Arguments: old source dir, strict source dir, QMBL data, weights root(s).
A root holds params.npz files under directories named after the instances.
"""
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import numpy as np


def engine(root, name):
    path = root/'train/engine.py'
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.Engine


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def points(E, p, inst, rng, count):
    # Geometry probes only, never use these energies as an estimate of a state.
    if 'lattice' in p and p['lattice'].size:
        from start import lattice_of
        sites = lattice_of(inst)[1].reshape(1,E.n,E.dim)
        x = sites + rng.normal(size=(count,E.n,E.dim))*0.16
        return 'ordered-jitter', (E.rs*x).reshape(count,-1)
    x = (rng.random((count,E.n,E.dim))*E.cell.box*E.rs).reshape(count,-1)
    tau = 0.025*E.rs**1.5/E.n**(1/3)
    for _ in range(4):
        x, _, ac = E.sample(p,x,tau,6,rng.integers(2**62))
        tau *= np.exp(ac-0.60)
    x, _, _ = E.sample(p,x,tau/8,4,rng.integers(2**62),drift=0)
    return 'uniform-short-relax', x


def summary(d):
    return dict(mean=float(d.mean()),sd=float(d.std(ddof=1)),max_abs=float(abs(d).max()),
                over_one=int(np.count_nonzero(abs(d)>1)))


def probe(Old, Fixed, data, path):
    name = path.parent.name
    if name == 'heg113':
        name = 'square_113_P_113_0_75'
    model = 'HEG2D' if name.startswith('square') else 'HEG3D'
    inst = json.loads((data/model/(name+'.json')).read_text())
    p = dict(np.load(path,allow_pickle=False))
    ref = Old(inst,p,'double')
    old, fixed = Old(inst,p,'float'), Fixed(inst,p,'float')
    count = 16 if ref.n>120 else 32
    seed = 62913 + ref.n + int(ref.rs)
    kind, x = points(ref,p,inst,np.random.default_rng(seed),count)
    a = 1e6/ref.n
    def calc(E,q):
        e,l,s,lap,g = E.energy(q,x)
        if not np.isfinite([e,l,s,lap,g]).all() or not (abs(s)==1).all():
            raise ValueError(name)
        return e*a,l,s,lap,g
    base = calc(ref,p)
    # An untrained perturbation, for checking cancellation only. Same positions.
    q = dict(p)
    key = 'u'+str(len(p['top'])-1)
    q[key] = p[key]*1.01
    change = calc(ref,q)[0]-base[0]
    record = dict(instance=model+'/'+name,weights=sha(path),seed=seed,n=count,
                  start=kind,control=summary(change),perturb=key,
                  positions=hashlib.sha256(x.tobytes()).hexdigest())
    for label,E in [('old',old),('strict',fixed)]:
        e,l,s,lap,g = calc(E,p)
        err = e-base[0]
        dist = abs(e-np.median(e))
        far = dist>8*np.median(dist)
        delta = calc(E,q)[0]-e
        record[label] = dict(energy=summary(err),after_outliers=summary(np.where(far,0,err)),
            outliers=int(far.sum()),wrong_sign=int((s!=base[2]).sum()),
            log_max=float(abs(l-base[1]).max()),grad2_max=float(abs(g-base[4]).max()),
            lap_max=float(abs(lap-base[3]).max()),delta_error=summary(delta-change),
            errors=err.tolist())
    print(name, *(record[k]['energy']['max_abs'] for k in ('old','strict')), file=sys.stderr,flush=True)
    return record


def main(original, patched, data, *roots):
    for f in ('state.py','train/engine.cpp'):
        assert sha(original/f)==sha(patched/f)
    sys.path.insert(0,str(original/'train'))
    Old = engine(original,'before')
    Fixed = engine(patched,'after')
    paths = sorted(path for root in roots for path in root.rglob('params.npz'))
    assert paths
    out = dict(compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],
               cpp=sha(original/'train/engine.cpp'),before=sha(original/'train/engine.py'),
               after=sha(patched/'train/engine.py'),state=sha(original/'state.py'),
               rows=[probe(Old,Fixed,data,f) for f in paths])
    print(json.dumps(out,indent=2,allow_nan=False))


if __name__=='__main__':
    main(*(Path(a).resolve() for a in sys.argv[1:]))
