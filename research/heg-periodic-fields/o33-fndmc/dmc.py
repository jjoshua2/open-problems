"""Checkpointed fixed-node DMC for 3D 14e rs=90, repeating modes/projector.py.

Same algorithm as the pilot (bounded drift, Metropolis accept/reject with
sign-change rejection, branching weight exp(-tau*eff*N*1e-6*clipped symmetric
energy), systematic resampling below 70% ESS), but:
 - initial walkers come from a fresh VMC sample of the 17-parameter paired state
   (the pilot archive ../banks/responseX14_90.npy is not present);
 - every step's per-replica observables are stored, so any projection window
   (projection length) can be analysed afterwards;
 - state is checkpointed (walkers, cached observables, weights, RNG, step,
   records) so a killed run warm-starts and continues.
"""
import sys, os, json, time, argparse, pickle
sys.path.insert(0, 'modes')
from verify import *

ap = argparse.ArgumentParser()
ap.add_argument('--tau', type=int, default=30)
ap.add_argument('--size', type=int, default=128)
ap.add_argument('--reps', type=int, default=8)
ap.add_argument('--seed', type=int, required=True)
ap.add_argument('--nodes', default='paired', choices=['paired', 'plain', 'all23'])
ap.add_argument('--tburn', type=float, default=5200.0, help='warmup imaginary time (a.u.), pilot 5200')
ap.add_argument('--tmeas', type=float, default=9600.0, help='measured imaginary time (a.u.), pilot 9600')
ap.add_argument('--init', default='/workspace/o33_14_rs90/init_bank.npy')
ap.add_argument('--out', required=True)
ap.add_argument('--ckpt-every', type=int, default=20)
ap.add_argument('--max-seconds', type=float, default=1e9)
a = ap.parse_args()

g, v, c = source('14_90')
if a.nodes == 'plain':
    v = np.r_[-1., -1., np.zeros(15)]
if a.nodes == 'all23':
    v = np.load('modes/all-14_90.npz')['node'].copy()
else:
    v = np.r_[v, np.zeros(6)]
tau = a.tau
size, reps = a.size, a.reps
shape = (reps, size); n = reps * size
dt = tau / g.r**2
clip = 6 * 75 * np.sqrt(60 / tau)
burn = int(np.ceil(a.tburn / tau)); count = int(np.ceil(a.tmeas / tau))

def obs(x):
    e, _, s, l, G, _ = details(g, x, c, v)
    f = 2 / (1 + np.sqrt(1 + 2 * dt * (G.reshape(-1, 14, 3)**2).sum(2)))
    drift = (G.reshape(-1, 14, 3) * f[:, :, None]).reshape(-1, 42)
    return e, s, l, drift

ck = a.out + '.ckpt.pkl'
if os.path.exists(ck):
    S = pickle.load(open(ck, 'rb'))
    print('resumed at step', S['j'], flush=True)
else:
    rng = np.random.default_rng(a.seed)
    bank = np.load(a.init).reshape(-1, 42)
    x = bank[rng.choice(len(bank), n, replace=False)].copy()
    e, s, l, V = obs(x)
    w = np.ones(shape) / size
    S = dict(j=-burn, x=x, e=e, s=s, l=l, V=V, w=w, rng=rng.bit_generator.state, rec=[], nresample=0)

def save_ck():
    tmp = ck + '.tmp'
    with open(tmp, 'wb') as f:
        pickle.dump(S, f, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp, ck)

rng = np.random.default_rng()
rng.bit_generator.state = S['rng']
t0 = time.time()
steps_done = 0
while S['j'] < count:
    j = S['j']
    x, e, s, l, V, w = S['x'], S['e'], S['s'], S['l'], S['V'], S['w']
    noise = rng.normal(size=x.shape)
    y = x + dt * V + np.sqrt(dt) * noise
    b, t, m, U = obs(y)
    q = (noise**2).sum(1)
    acc_arg = np.minimum(0., 2 * (m - l) + .5 * (q - ((noise + np.sqrt(dt) * (V + U))**2).sum(1)))
    accept = (s == t) & (np.log(rng.random(n)) < acc_arg)
    eff = (q * accept).reshape(shape).sum(1) / q.reshape(shape).sum(1)
    old = e.copy()
    for p, r in [(e, b), (s, t), (l, m), (V, U), (x, y)]:
        p[accept] = r[accept]
    x -= g.L * np.rint(x / g.L)
    energy = .5 * (old + e)
    delta = np.clip(energy + 8520, -clip, clip)
    if j >= -burn // 2:
        w *= np.exp(-tau * eff[:, None] * g.n * 1e-6 * delta.reshape(shape))
        w /= w.sum(1)[:, None]
    ess = 1 / (size * (w * w).sum(1))
    # records for every step from the beginning (including warmup), per replica
    S['rec'].append(np.stack([(w * e.reshape(shape)).sum(1), accept.reshape(shape).mean(1), eff, ess,
                              (abs(energy + 8520) > clip).reshape(shape).mean(1),
                              (s != t).reshape(shape).mean(1)], 1))
    nres = 0
    for i in np.flatnonzero(ess < .7):
        idx = (np.arange(size) + rng.random()) / size
        ii = np.searchsorted(np.cumsum(w[i]), idx) + i * size
        for p in [x, e, s, l, V]:
            p[i * size:i * size + size] = p[ii]
        w[i] = 1. / size
        nres += 1
    S['nresample'] += nres
    S['j'] = j + 1
    S['rng'] = rng.bit_generator.state
    steps_done += 1
    if steps_done % a.ckpt_every == 0:
        save_ck()
        el = time.time() - t0
        print(f'step {S["j"]} / {count}  elapsed {el:.0f}s  {el/steps_done*1000:.1f} ms/step', flush=True)
        if el > a.max_seconds:
            print('max seconds reached, exiting after checkpoint', flush=True)
            sys.exit(0)
save_ck()
z = np.asarray(S['rec'])  # (burn+count, reps, 6)
# pilot-style summary over the measurement window j>=0 i.e. records[burn:]
zm = z[burn:]
per_rep = zm[:, :, 0].mean(0)
ans = dict(seed=a.seed, tau=tau, size=size, reps=reps, burn=burn, count=count, nodes=a.nodes,
           tburn=a.tburn, tmeas=a.tmeas, clip=clip,
           mean=zm.mean((0, 1)).tolist(), runs=per_rep.tolist(),
           se=[float(per_rep.mean()), float(per_rep.std(ddof=1) / np.sqrt(reps))],
           half=zm[:, :, 0].reshape(2, -1, reps).mean(1).tolist(), nresample=S['nresample'])
np.savez_compressed(a.out + '.series.npz', rec=z, burn=burn, count=count, tau=tau)
json.dump(ans, open(a.out + '.json', 'w'), indent=1)
print('DONE', a.out, np.round(ans['se'], 3), np.round(ans['mean'][1:], 5), flush=True)
