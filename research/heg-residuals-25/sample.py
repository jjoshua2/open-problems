"""Generate research ensembles for residual tests. Run each PR in a fresh process.
Uses only reviewed, SHA-pinned state modules. Never a verifier score."""
import sys, json, hashlib, time
from pathlib import Path
import numpy as np
import jax
import jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
from qrec_verify import continuum as C

pr, seed, chains, draws, thin = map(int, sys.argv[1:6])
one = "--one" in sys.argv[6:]
use_jax = "--jax-walk" in sys.argv[6:]
replay = "--replay" in sys.argv[6:]
if use_jax and (replay or pr != 51):
    raise ValueError("Use --jax-walk only to generate a 3D trajectory")
d = Path(str(pr))
p_files = {39: ("c66b5f4bf509cf570346433c9820421f4e29cfb898f08f67ae1f9022968e3a94",
                "0a550cabaf710bfa0c143a06fbcbc1ce41919ed92eb5d995a9c5d70ad4c72b83"),
           51: ("b8724732e5c92b88d6f43679e9be127ac74e4df1d0433131996437cbe23f8978",
                "2c1fcb182196e1e482e865620157895e7946731906a55af6ded4f195f2540ca1")}
if pr in (38,50):
    pins = {v['path']:v['sha256'] for v in json.loads(Path("followup/density-inputs.json").read_text())}
    p_files[pr] = (pins[f"{pr}/params.npz"], pins[f"{pr}/state.py"])
for f, h in zip(("params.npz", "state.py"), p_files[pr]):
    assert hashlib.sha256((d/f).read_bytes()).hexdigest() == h
inst = json.loads((d/"instance.json").read_text())
cell = C.cell_from_instance(inst)
A, n, dim = cell.A, cell.n, cell.dim
nc = dim*n
params = dict(np.load(d/"params.npz"))
rng = np.random.default_rng(seed)
x = (rng.random((chains, n, dim)) @ A).reshape(chains, nc)
t0 = time.time()
def log(*args):
    print(round(time.time() - t0, 2), *args, flush=True)

if not use_jax:
    import par
    if pr in (38,39):
        P = par.Par()
        lib = par.sjb(P, inst, params)
    else:
        sys.path.insert(0, str(d.resolve()))
        import state, par51
        P, lib = par51.prepare(inst, params, state)
    ker = par.Kern(lib, P, nc)
    run = ker.run
    _, la = ker.logpsi(x)
    def kinetic(x):
        a, b, c = np.empty((3, len(x)))
        g = np.empty_like(x)
        ker.l.lapl(x, len(x), a, b, c, g.ctypes.data)
        return ker.logpsi(x)[0], a, -.5*(b+c), g
else:
    sys.path.insert(0, str(d.resolve()))
    import state
    single = state.make(inst, jnp)
    def psi(x):
        return single(params, x)
    lp = jax.vmap(lambda z: psi(z)[1])
    la = np.array(jax.jit(lp)(x))
    length = A[0, 0]
    assert np.allclose(A, length*np.eye(dim))
    @jax.jit
    def steps(x, la, step, disp, logu):
        def move(carry, r):
            x, la = carry
            z = x + r[0]*step
            y = z - length*jnp.floor(z/length)
            lb = lp(y)
            a = r[1] < 2*(lb-la)
            return (jnp.where(a[:, None], y, x), jnp.where(a, lb, la)), a
        (x, la), a = jax.lax.scan(move, (x, la), (disp, logu))
        return x, la, a
    def run(x, la, step, disp, logu, A):
        return steps(x, la, step, disp, logu)
def sweep(k):
    if one:
        disp = np.zeros((k,chains,n,dim))
        disp[np.arange(k)[:,None], np.arange(chains), rng.integers(n, size=(k,chains))] = rng.normal(size=(k,chains,dim))
        disp = disp.reshape(k,chains,nc)
    else:
        disp = rng.normal(size=(k,chains,nc))
    return run(x, la, step, disp, np.log(rng.random((k,chains))), A)
fn = d/f"{seed}.npz"
step = (1. if one else .3)*C.spacing(cell)
factor = n if one else 1
done = 0
if replay:
    archive = np.load(fn)
    xx, logs = archive["x"], archive["logabs"]
    assert xx.shape == (chains,draws,nc)
    step, done = float(archive["step"]), int(archive["burn"])
    rates = [float(archive["acc"])]
else:
    while done < C.burn_moves(cell, step, 2000*factor, 4*factor):
        x, la, acc = sweep(50)
        step *= np.exp(np.mean(np.asarray(acc))-.5)
        done += 50
        if done%500 == 0:
            log('burn', done, step)
    xx, logs, rates = [], [], []
    for i in range(draws):
        x, la, acc = sweep(thin)
        xx.append(np.array(x))
        logs.append(np.array(la))
        rates.append(np.mean(np.array(acc)))
        if (i+1)%128 == 0:
            log('draw', i+1, np.mean(rates))
    xx = np.ascontiguousarray(np.stack(xx, axis=1))
    logs = np.stack(logs, axis=1)
    assert np.isfinite(xx).all()
    np.savez(fn, x=xx, logabs=logs, step=step, acc=np.mean(rates), burn=done)
    if use_jax:
        sys.exit(0)
ew = C.Ewald.build(A)
pot = jax.jit(jax.vmap(ew.energy_fn(n)))
def batch(fn, m):
    for j in range(0, chains*draws, m):
        yield fn(xx.reshape(-1, nc)[j:j+m])
v = np.concatenate([np.asarray(a) for a in batch(pot, 64)])
log('ewald', v.mean()/n)
out = []
m = 256 if pr in (38,39) else 16
for i, z in enumerate(batch(kinetic, m)):
    out.append(tuple(np.asarray(b) for b in z))
    if i*m%4096==0:
        log('kinetic', i*m)
s, la, tl, g = [np.concatenate(z) for z in zip(*out)]
assert np.allclose(la, logs.ravel(), rtol=0, atol=1e-8)
e = (v+tl).reshape(chains, draws)
assert np.isfinite(e).all()
np.savez(fn, x=xx, logabs=logs, step=step, acc=np.mean(rates), burn=done, one=one, thin=thin,
         sign=s.reshape(logs.shape), t=tl.reshape(logs.shape), e=e, g=g.reshape(xx.shape))
log('research only', fn, e.mean()*1e6/n, e.mean(1).std(ddof=1)*1e6/n/np.sqrt(chains))
