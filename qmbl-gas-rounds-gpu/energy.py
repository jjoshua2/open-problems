"""python energy.py STATE.npz SAMPLES OUT.json [--walkers 4096] [--burn 200] [--moves 10] [--seed 11] [--random]: the energy of a state with our own sampler on one or several GPUs, like
own.py of qmbl-gas-rounds. Walkers are independent, so the error comes from the spread of their means. --random: uniform random positions at the start, not the walkers of the training.
The last line compares two forms of the kinetic energy, which have the same mean only if the walkers really follow psi^2: a test of the sampler that needs no other program.
A run that was stopped goes on where it was when the same command is given again (OUT.json.run.npz, written every five minutes and when the time in STOP_AT is over).
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import argparse
import json
import os
import time

import numpy as np

from devices import Crowd
from gas import Gas
from helpers import LATER, load, over, write

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('state')
    ap.add_argument('samples', type=int)
    ap.add_argument('out')
    ap.add_argument('--walkers', type=int, default=4096)
    ap.add_argument('--burn', type=int, default=200)
    ap.add_argument('--moves', type=int, default=10)
    ap.add_argument('--seed', type=int, default=11)
    ap.add_argument('--random', action='store_true')
    ap.add_argument('--near', type=int, default=0)
    ap.add_argument('--far', type=int, default=0)
    ap.add_argument('--slots', type=int, default=0)
    ap.add_argument('--real', default='float32')
    ap.add_argument('--det', default='float64')
    a = ap.parse_args()
    s, inst, p = load(a.state)
    g = Gas(inst, p, a.real, a.det, a.slots)
    C, rng, T0, num = Crowd(g, a.near, a.far), np.random.default_rng(a.seed), time.time(), g.numbers(p)
    n, rs, N = g.n, g.rs, a.walkers
    x, tau, seed = np.resize(s['x'], (N, s['x'].shape[1])) / rs, float(s['tau']) / rs**2, lambda: int(rng.integers(2**31))
    if a.random:
        x, tau = rng.random((N, n, g.dim)) * g.cell.box, tau / 4
    e, T, kin, run, saved = [], [], lambda r: (-0.5 * np.asarray(r[3] + r[4]), 0.5 * np.asarray(r[4])), a.out + '.run.npz', time.time()
    if os.path.exists(run):
        z = np.load(run, allow_pickle=True)
        x, tau, e, T, rng.bit_generator.state = C.place(z['x']), float(z['tau']), list(z['e']), list(z['T']), z['rng'].item()
        assert z['x'].shape == (N, n * g.dim), 'the stopped run had another number of walkers: remove ' + run
        print('goes on after', len(e) * N, 'samples', flush=True)
    else:
        x = C.place(x)
        for i in range(a.burn // 10):
            x, _, ac = C.walk(num, x, seed(), tau, 10)
            tau *= np.exp(ac - 0.6)
    while len(e) * N < a.samples:
        t1 = time.time()
        x, _, _ = C.walk(num, x, seed(), tau / 8, 1, drift=False)  # out of places right next to a zero of psi
        x, _, ac = C.walk(num, x, seed(), tau, a.moves)
        r = C.energy(num, x)
        e.append(np.asarray(r[0]) / n * 1e6)
        T.append(np.array(kin(r)) / rs**2 / n * 1e6)
        m = np.array(e).mean(0)
        print('%d samples %.2f +- %.2f, spread %.1f, acceptance %.2f, t %.0f' % (len(e) * N, m.mean(), m.std(ddof=1) / N**0.5, np.std(e), ac, time.time() - T0), flush=True)
        late = over(1.2 * (time.time() - t1))  # the next samples would not be finished in time
        if len(e) * N < a.samples and (late or time.time() - saved > 300):
            saved = time.time()
            write(run, x=np.asarray(x, float).reshape(N, -1), tau=tau, e=np.array(e), T=np.array(T), rng=rng.bit_generator.state)
            if late:
                print('time is over', flush=True)
                raise SystemExit(LATER)
    e = np.array(e)
    m = e.mean(0)
    out = dict(energy=m.mean(), error=m.std(ddof=1) / N**0.5, spread=float(np.std(e)), samples=e.size, walkers=N, burn=a.burn, moves=a.moves, random=a.random)
    out |= dict(first_half=e[: max(1, len(e) // 2)].mean(), second_half=e[len(e) // 2 :].mean(), lowest=e.min(), highest=e.max(), real=a.real, det=a.det, seconds=time.time() - T0)
    T = np.array(T).mean(0)
    off = T[1] - T[0]
    out |= dict(kinetic=T[0].mean(), kinetic_from_gradient=T[1].mean(), error_of_difference=off.std(ddof=1) / N**0.5)
    json.dump({k: v if isinstance(v, (int, str, bool)) else float(v) for k, v in out.items()}, open(a.out, 'w'), indent=1)
    if os.path.exists(run):
        os.remove(run)
    print('E %.2f +- %.2f uHa per electron, %d samples; halves %.2f and %.2f; lowest and highest %.0f %.0f' % (out['energy'], out['error'], e.size, out['first_half'], out['second_half'], e.min(), e.max()))
    print('kinetic energy %.2f, from the gradient alone %.2f: difference %.2f +- %.2f' % (T[0].mean(), T[1].mean(), off.mean(), out['error_of_difference']))
