"""Frozen, zero-refit transfer to two other rs values. No accepted scores."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
from paired import compare, pool, describe
import basis2
import transfer3

ROOT = Path('followup')
OUT = ROOT/'evidence'
GROUPS = {38:(380301,380302),50:(500301,500302)}


def save(name, value):
    (OUT/(name+'.json')).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')


def setup(pr):
    assert pr in GROUPS
    for row in json.loads((ROOT/'density-inputs.json').read_text()):
        if row['path'].startswith(str(pr)+'/'):
            assert hashlib.sha256(Path(row['path']).read_bytes()).hexdigest()==row['sha256']
    inst = json.loads(Path(f'{pr}/instance.json').read_text())
    rs = inst['params']['rs']
    assert rs=={38:30,50:60}[pr]
    model = 'primary' if pr==38 else 'both'
    spec = json.loads((ROOT/'models.json' if pr==38 else ROOT/'transfer3.json').read_text())['models'][model]
    return inst,spec,40./rs


def emit():
    setup(38)
    setup(50)
    base = Path('38/state.py').read_text()
    assert base.count('def build(instance):')==1
    a = (ROOT/'square.py').read_text()
    suffix = a[a.index('# Frozen primary correction'):]
    suffix = suffix.replace('40*np.sqrt(21*np.pi)','30*np.sqrt(21*np.pi)')
    suffix = suffix.replace('21_0_40','21_0_30').replace('rs=40','rs=30')
    (ROOT/'square30.py').write_text(base.replace('def build(instance):','def base_build(instance):').rstrip()+'\n\n'+suffix)
    b = (ROOT/'radial3.py').read_text()
    # Cubic parent already divides positions by rs before the Fourier transform.
    (ROOT/'radial60.py').write_text(b.replace('7_7_40','7_7_60').replace('rs=40','rs=60'))


def tilt(pr, x, spec, factor):
    module = basis2 if pr==38 else transfer3
    # x' = (40 / rs) x. First and second derivatives in the physical coordinates.
    for ix, parts in module.blocks(x*factor):
        u,g,l = basis2.changes(*parts,spec)
        yield ix,u,g*factor,l*factor**2


def evaluate(seed):
    pr = seed//10000
    assert seed in GROUPS[pr]
    inst,spec,factor = setup(pr)
    z = np.load(f'{pr}/{seed}.npz')
    x,g0 = z['x'].reshape(-1,42), z['g'].reshape(-1,42)
    scale = 1e6/inst['n_sites']
    e = z['e']*scale
    assert e.shape==(64,1536) and int(z['thin'])==inst['n_sites']
    assert bool(z['one'])==(seed==GROUPS[pr][1])
    rows = np.empty((len(x),3))
    for ix,u,g,l in tilt(pr,x,spec,factor):
        c = .5*np.sum(g*g,axis=1)
        de = -(.5*l+np.sum(g0[ix]*g,axis=1)+c)
        rows[ix] = np.stack((u,scale*c,scale*de),axis=1)
    out = compare(e,{'transfer':rows.T.reshape(3,*e.shape)}, {'total':('transfer','parent')})
    out.update(seed=seed,variant='single' if bool(z['one']) else 'collective',
               chains=len(e),draws=e.shape[1],burn=int(z['burn']),acceptance=float(z['acc']),
               step=float(z['step']),energy=describe(e),logabs=describe(z['logabs']),
               mean_parent_energy=e.mean(),se_parent_energy=e.mean(1).std(ddof=1)/np.sqrt(len(e)))
    save(f'density-{seed}',out)
    print(seed,out['shifts']['total']['gradient_cost']['delta'],flush=True)


def check(pr,full,*,adapted=False):
    import jax
    jax.config.update('jax_enable_x64',True)
    from qrec_verify import continuum as C, external as EX, molecule as M
    inst,spec,factor = setup(pr)
    cell = C.cell_from_instance(inst)
    module = {38:'square30',50:'radial60'}[pr]
    seeds = GROUPS[pr]
    if adapted:
        assert full
        spec = json.loads((ROOT/f'adapt-{pr}.json').read_text())['models']['full']
        module = {38:'adapt30',50:'adapt60'}[pr]
        seeds = tuple(s+10 for s in seeds)
    source = ROOT/(module+'.py') if full else Path(f'{pr}/state.py')
    params = Path(f'{pr}/params.npz')
    def data(seed):
        with np.load(f'{pr}/{seed}.npz') as z:
            return [C.spread_pick(z[name].reshape(64,1536,-1),128) for name in ('x','sign','logabs','t','g')]
    x,sign,la,t,g = map(np.concatenate,zip(*(data(s) for s in seeds)))
    sign,la,t = sign.ravel(),la.ravel(),t.ravel()
    if full:
        for ix,u,du,lu in tilt(pr,x,spec,factor):
            la[ix] += u
            t[ix] -= .5*lu+np.sum((g[ix]+.5*du)*du,axis=1)
            g[ix] += du
    chunk = 8
    record = dict(instance=inst['instance_id'],seeds=seeds,positions=len(x),chunk=chunk,
                  state_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  params_sha256=hashlib.sha256(params.read_bytes()).hexdigest())
    st = EX.load_state(f'jax:{source.resolve()}:build',str(params.resolve()),inst)
    try:
        assert st.model.exported
        lp = C.logpsi_fn(st.model,st.variables)
        def apply(fn):
            f = jax.jit(fn)
            return [jax.device_get(f(x[i:i+chunk])) for i in range(0,len(x),chunk)]
        logs = np.concatenate(apply(lp))
        record.update(log_error=abs(logs.real-la).max(),phase_error=abs(np.exp(1j*logs.imag)-sign).max())
        print(pr,full,record,flush=True)
        assert max(record['log_error'],record['phase_error'])<1e-9
        for method in ('revrev','fdpsi'):
            kin,tg = map(np.concatenate,zip(*apply(M.kinetic_parts_batched(lp,42,method,C.fd_step(cell)))))
            diff = abs(t-kin)
            record[method] = dict(max_total_hartree=diff.max(),rms_total_hartree=np.sqrt(np.mean(diff**2)),
                                  grad_error=abs(tg-.5*np.sum(g*g,axis=1)).max())
            print(method,record[method],flush=True)
            assert diff.max()<(1e-9 if method=='revrev' else 1e-5) and record[method]['grad_error']<1e-8
    finally:
        st.close()
    save(f'adapt-{pr}-check' if adapted else f'density-{pr}-'+('full' if full else 'base'),record)


if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='emit':
            emit()
        elif arg=='pool':
            for pr,seeds in GROUPS.items():
                runs = [json.loads((OUT/f'density-{s}.json').read_text()) for s in seeds]
                save(f'density-{pr}',dict(seeds=seeds,draws=2*64*1536,pooled=pool(runs)))
        elif arg.startswith('check'):
            _,number,kind = arg.split('-')
            assert kind in ('base','full')
            check(int(number),kind=='full')
        else:
            evaluate(int(arg))
