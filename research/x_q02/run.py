"""Checkpointed paired direct MCMC. One process per state.
usage: run.py STATE STEP_RS SEED CHAINS BLOCKS_TARGET BLOCKLEN STRIDE WARMUP
Chains alternate uniform (even) and compressed (odd, positions within 0.14 L) starts.
Each block stores BLOCKLEN retained configurations per chain, STRIDE proposals apart.
Checkpoint: ckpt_<state>.npz with positions, current logpsi, RNG state, counters, acceptance counts.
Blocks: blocks_<state>/block_XXXX.npz."""
import sys, os, json, time
import numpy as np, jax.numpy as jnp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from engine import State, L, RS

which, step_rs, seed, C, target, BL, stride, warm = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8])
step = step_rs * RS
tag = which
ck = f'ckpt_{tag}.npz'
bd = f'blocks_{tag}'; os.makedirs(bd, exist_ok=True)
S = State(which)

def init():
    rng = np.random.default_rng(seed)
    x = np.empty((C, 42))
    for c in range(C):
        sc = 1.0 if c % 2 == 0 else 0.14
        x[c] = sc * L * (rng.uniform(size=42) - 0.5)
    l = S.logpsi(x)
    # rare -inf guard
    return dict(x=x, l=l, rng=rng, it=0, warm_done=0, block=0, acc=np.zeros(C), prop=np.zeros(C))

def save(st):
    tmp = ck + '.tmp.npz'
    np.savez(tmp, x=st['x'], l=st['l'], it=st['it'], block=st['block'], acc=st['acc'], prop=st['prop'],
             rng=json.dumps(st['rng'].bit_generator.state), step_rs=step_rs, seed=seed)
    os.replace(tmp, ck)

def load():
    z = np.load(ck)
    rng = np.random.default_rng()
    rng.bit_generator.state = json.loads(str(z['rng']))
    return dict(x=z['x'], l=z['l'], rng=rng, it=int(z['it']), block=int(z['block']), acc=z['acc'], prop=z['prop'])

st = load() if os.path.exists(ck) else init()
def sweep(st, record_acc):
    rng = st['rng']
    prop = st['x'] + step * rng.normal(size=st['x'].shape)
    l2 = S.logpsi(prop)
    a = np.log(rng.uniform(size=C)) < 2 * (l2 - st['l'])
    st['x'] = np.where(a[:, None], prop, st['x']); st['l'] = np.where(a, l2, st['l'])
    if record_acc:
        st['acc'] += a; st['prop'] += 1

t0 = time.time()
while st['it'] < warm:
    sweep(st, False); st['it'] += 1
    if st['it'] % 200 == 0:
        save(st); print('warm', st['it'], 'logpsi', np.round(st['l'], 2), 'elapsed', round(time.time()-t0), flush=True)
save(st)
while st['block'] < target:
    xs = np.empty((C, BL, 42)); ls = np.empty((C, BL))
    a0 = st['acc'].copy(); p0 = st['prop'].copy()
    for b in range(BL):
        for s in range(stride):
            sweep(st, True); st['it'] += 1
        xs[:, b] = st['x']; ls[:, b] = st['l']
    # evaluate local energies for both... only own state here; cross logpsi later
    flat = xs.reshape(-1, 42)
    out = S.local(flat)
    err = np.abs(out['logpsi'] - ls.reshape(-1)).max()
    blk = st['block']
    np.savez(f'{bd}/block_{blk:04d}.npz', x=xs, logpsi=ls, eloc=out['eloc'].reshape(C, BL), kgrad=out['kgrad'].reshape(C, BL),
             V=out['V'].reshape(C, BL), acc=((st['acc']-a0)/np.maximum(st['prop']-p0, 1)), logcheck=err, it=st['it'])
    st['block'] += 1
    save(st)
    print('block', blk, 'E', round(float(out['eloc'].mean()), 2), 'kgap', round(float((out['eloc']-out['kgrad']).mean()), 2),
          'acc', np.round((st['acc']-a0)/np.maximum(st['prop']-p0, 1), 3).tolist(), 'logcheck', err, 'elapsed', round(time.time()-t0), flush=True)
print('done', flush=True)
