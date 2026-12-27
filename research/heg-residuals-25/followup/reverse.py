"""Independent research sampling FROM the candidate. Never import a native kernel into verify.py."""
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np
import jax
jax.config.update('jax_enable_x64', True)
from qrec_verify import continuum as C
import par
from closure import L, tilt
from modes import shells
from paired import describe, compare, pool

OUT = Path('followup/evidence')
OUT.mkdir(exist_ok=True)
SPEC = json.loads(Path('closure-frozen.json').read_text())
INST = json.loads(Path('39/instance.json').read_text())
assert INST['instance_id']=='HEG2D/square_21_P_21_0_40'
assert hashlib.sha256(Path('39/params.npz').read_bytes()).hexdigest()=='c66b5f4bf509cf570346433c9820421f4e29cfb898f08f67ae1f9022968e3a94'
assert hashlib.sha256(Path('harmonics.py').read_bytes()).hexdigest()=='273344f58c68d7d8bcb613e86f10b8edd17a934a9dbe09f41a37822297aa3125'
SCALE = 1e6/21
SEEDS = [390260,390261]
A = SPEC['coefficients']
TRI = np.array(SPEC['triangles'])
B = A[-1]/(21**1.5*len(TRI))
SHELLS = [k for m,k in shells(39) if f'c_{m}' in SPEC['features']]
K = np.vstack(SHELLS)
Q = np.rint(K*L/(2*np.pi)).astype(int)
M = np.concatenate([np.full(len(k),a/(len(k)*21)) for a,k in zip(A,SHELLS)])
T = np.array([[np.where((Q==absign*q).all(1))[0].item()
               for q in t for absign in [1 if tuple(q)>(0,0) else -1]] for t in TRI])
NEG = np.array([[tuple(q)<(0,0) for q in t] for t in TRI])
np.add.at(M,T.ravel(),-B)

def log_tilt(x):
    z = x.reshape(-1,21,2) @ K.T
    rho = np.cos(z).sum(1)+1j*np.sin(z).sum(1)
    triple = np.where(NEG,rho[:,T].conj(),rho[:,T]).prod(2).real
    return np.tanh((rho.real**2+rho.imag**2)@M + B*(triple+42).sum(1) - SPEC['center'])


def parent():
    params = par.Par()
    lib = par.sjb(params,INST,dict(np.load('39/params.npz')))
    return par.Kern(lib,params,42)


def sample(seed, *, seeds=SEEDS, log_fn=log_tilt, parts_fn=None):
    path = Path(f'39/{seed}.npz')
    if path.exists():
        raise FileExistsError(path)
    assert seed in seeds
    one = seed==seeds[-1]
    if parts_fn is None:
        parts_fn = lambda x: tilt(x,SPEC)
    chains,draws,thin = 64,1536,21
    rng = np.random.default_rng(seed)
    kernel = parent()
    cell = C.cell_from_instance(INST)
    np.testing.assert_allclose(cell.A, np.eye(2)*L)
    tic = time.perf_counter()
    def log(*msg):
        print(round(time.perf_counter()-tic,1), *msg,flush=True)
    x = rng.uniform(0,L,size=(chains,42))
    def amplitude(y):
        return kernel.logpsi(y)[1]+log_fn(y)
    la = amplitude(x)
    np.testing.assert_allclose(log_fn(x),parts_fn(x)[0],rtol=0,atol=1e-12)
    step = (1 if one else .3)*C.spacing(cell)
    def sweep(k):
        nonlocal x, la
        total = 0
        for _ in range(k):
            if one:
                ii = 2*rng.integers(21,size=(chains,1))+np.arange(2)
                y = x.copy()
                y[np.arange(chains)[:,None],ii] += step*rng.normal(size=(chains,2))
            else:
                y = x+step*rng.normal(size=x.shape)
            y -= L*np.floor(y/L)
            lb = amplitude(y)
            assert np.isfinite(lb).all()
            ok = np.log(rng.random(chains)) < 2*(lb-la)
            x[ok],la[ok] = y[ok],lb[ok]
            total += ok.sum()
        return total/(k*chains)
    factor = 21 if one else 1
    done = 0
    while done<C.burn_moves(cell,step,2000*factor,4*factor):
        step *= np.exp(sweep(50)-.5)
        done += 50
        if done%2000==0:
            log('burn',done, step)
    xx = np.empty((chains,draws,42))
    logs = np.empty((chains,draws))
    rates = []
    for t in range(draws):
        rates.append(sweep(thin))
        xx[:,t],logs[:,t] = x,la
        if (t+1)%256==0:
            log('draw',t+1,np.mean(rates))
    ew = C.Ewald.build(cell.A)
    pot = jax.jit(jax.vmap(ew.energy_fn(21)))
    flat = xx.reshape(-1,42)
    v = np.concatenate([np.asarray(pot(flat[i:i+64])) for i in range(0,len(flat),64)])
    log('potential',v.mean()/21)
    rows = []
    for i in range(0,len(flat),256):
        x = flat[i:i+256]
        a,b,c = np.empty((3,len(x)))
        g = np.empty_like(x)
        kernel.l.lapl(x,len(x),a,b,c,g.ctypes.data)
        sign = kernel.logpsi(x)[0]
        u,du,lu = parts_fn(x)
        cost = .5*(du*du).sum(1)
        shift = -.5*lu-(g*du).sum(1)-cost
        rows.append((sign,a+u,-.5*(b+c)+shift,g+du,u,cost,shift))
    sign,pred,t,g,u,cost,shift = [np.concatenate(q) for q in zip(*rows)]
    shape = logs.shape
    np.testing.assert_allclose(pred,logs.ravel(),rtol=0,atol=1e-8)
    e = (t+v).reshape(shape)
    assert np.isfinite(e).all()
    np.savez(path,x=xx,logabs=logs,step=step,acc=np.mean(rates),burn=done,one=one,thin=thin,
             sign=sign.reshape(shape),t=t.reshape(shape),e=e,g=g.reshape(xx.shape),
             u=u.reshape(shape),cost=cost.reshape(shape),shift=shift.reshape(shape))
    log('research only',seed,e.mean()*SCALE)


def assess(seed):
    z = np.load(f'39/{seed}.npz')
    e = z['e']*SCALE
    # Starting from corrected psi, multiplying by exp(-U) gives the parent.
    # Gradient cost is even under U -> -U, direct local shift simply reverses.
    out = compare(e,dict(original=(-z['u'],SCALE*z['cost'],-SCALE*z['shift'])),
                  {'candidate_minus_original':('parent','original')})
    out.update(seed=seed,variant='single' if bool(z['one']) else 'collective',
               draws=e.shape[1],chains=len(e),burn=int(z['burn']),acceptance=float(z['acc']),
               step=float(z['step']),energy=describe(e),logabs=describe(z['logabs']),
               candidate_mean=e.mean(),candidate_se=e.mean(1).std(ddof=1)/np.sqrt(len(e)))
    (OUT/f'{seed}.json').write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')
    print(seed,out['candidate_mean'],out['candidate_se'],out['shifts']['candidate_minus_original']['gradient_cost']['delta'])
    return out


if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='pool':
            runs = [assess(s) for s in SEEDS]
            out = dict(seeds=SEEDS,draws=sum(r['draws']*r['chains'] for r in runs),pooled=pool(runs))
            (OUT/'reverse.json').write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')
            print(out['pooled'])
        else:
            sample(int(arg))
            assess(int(arg))
