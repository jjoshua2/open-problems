"""Independent kinetic/phase check for the new ensembles. Does not score a run."""
import json
import sys
from pathlib import Path
import hashlib
import numpy as np
import jax
jax.config.update('jax_enable_x64', True)
from qrec_verify import continuum as C, external as EX
from closure import tilt
import closure3
import basis2

OUT = Path('followup/evidence')
ROOT = Path('followup')
MODELS = {'harmonics':(39,Path('harmonics.py')), 'square':(39,ROOT/'square.py'), 'cubic':(51,ROOT/'cubic.py'),
          'radial3':(51,ROOT/'radial3.py')}


def reference(name,pr):
    seeds = [390260,390261] if pr==39 else [510260,510261,510262,510263]
    def batch(seed):
        z = np.load(f'{pr}/{seed}.npz')
        def pick(key):
            a = z[key]
            return C.spread_pick(a.reshape(64,1536,-1),256//len(seeds))
        return [pick(k) for k in ('x','sign','logabs','t','e','g')]
    xs,s,l,t,e,g = [np.concatenate(z) for z in zip(*(batch(seed) for seed in seeds))]
    if name=='square':
        base = json.loads(Path('closure-frozen.json').read_text())
        fit = json.loads((ROOT/'models.json').read_text())['models']['primary']
        u0,g0,l0 = tilt(xs,base)
        u1,g1,l1 = basis2.changes(*basis2.features(xs),fit)
        du,dg,dl = u1-u0,g1-g0,l1-l0
    elif name=='cubic':
        subset = json.loads((OUT/'subsets.json').read_text())
        spec = json.loads(Path('closure3-frozen.json').read_text())
        spec['coefficients'][2] = 0.
        spec['center'] = np.dot(subset['centers'],spec['coefficients'])
        du,dg,dl = closure3.tilt(xs,spec)
    elif name=='radial3':
        from transfer3 import MODEL, features
        fit = json.loads(MODEL.read_text())['models']['both']
        du,dg,dl = basis2.changes(*features(xs),fit)
    else:
        du,dg,dl = np.zeros(len(xs)),np.zeros_like(xs),np.zeros(len(xs))
    shift = -.5*dl-((g+.5*dg)*dg).sum(1)
    return xs,s[:,0],l[:,0]+du,t[:,0]+shift,e[:,0]+shift,g+dg,seeds


def check(name):
    pr,source = MODELS[name]
    inst = json.loads(Path(f'{pr}/instance.json').read_text())
    inst['rows'] = []
    cell = C.cell_from_instance(inst)
    ew = C.Ewald.build(cell.A)
    x,sign,logabs,kin,energy,grad,seeds = reference(name,pr)
    chunk = 8
    out = dict(state_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),seeds=seeds,positions=len(x),
               chunk=chunk,units='atomic units for total energy and gradient terms')
    st = EX.load_state('jax:'+str(source.resolve())+':build',str(Path(f'{pr}/params.npz').resolve()),inst)
    def batches(fn):
        return [jax.device_get(fn(x[i:i+chunk])) for i in range(0,len(x),chunk)]
    try:
        lp = np.concatenate(batches(jax.jit(C.logpsi_fn(st.model,st.variables))))
        out.update(log_max=float(abs(lp.real-logabs).max()),phase_max=float(abs(np.exp(1j*lp.imag)-sign).max()))
        print(name,out,flush=True)
        assert max(out['log_max'],out['phase_max'])<1e-9
        for method in ('revrev','fdpsi'):
            fn = jax.jit(C.local_energy_parts_fn(st.model,st.variables,cell,ew,method))
            e,t,g = map(np.concatenate,zip(*batches(fn)))
            diff = abs(t-kin)
            row = dict(kinetic_max=float(diff.max()),kinetic_rms=float(np.sqrt((diff*diff).mean())),
                       energy_max=float(abs(e-energy).max()),gradient_energy_max=float(abs(g-.5*((grad*grad).sum(1))).max()))
            print(method,row,flush=True)
            assert all(np.isfinite(v) for v in row.values())
            assert max(row['energy_max'],row['kinetic_max']) < (1e-9 if method=='revrev' else 1e-5)
            assert row['gradient_energy_max']<1e-8
            out[method] = row
    finally:
        st.close()
    (OUT/(name+'-cross.json')).write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')


if __name__=='__main__':
    for name in sys.argv[1:]:
        check(name)
