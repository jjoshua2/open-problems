"""python own.py STATE.npz SAMPLES OUT.json [--walkers 512] [--burn 0] [--moves 10] [--seed 11]: the energy of a state with our own sampler (moves of all electrons along the drift), to compare with the runs of the verifier's code.
Starts are the stored walkers of the training after --burn moves, or uniform random positions with --random. Those first make plain moves (up to --plain) until none is far below ordinary log psi:
with moves along the drift a quarter of them stood still for hundreds of moves, because psi is tiny there and the drift is huge. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import argparse

from train import *

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('state')
    ap.add_argument('samples', type=int)
    ap.add_argument('out')
    ap.add_argument('--walkers', type=int, default=512)
    ap.add_argument('--burn', type=int, default=200)
    ap.add_argument('--moves', type=int, default=10)
    ap.add_argument('--seed', type=int, default=11)
    ap.add_argument('--random', action='store_true')
    ap.add_argument('--plain', type=int, default=4000)
    a = ap.parse_args()
    s, inst, p = load(a.state)
    E, rng, T0 = Engine(inst, p, 'double'), np.random.default_rng(a.seed), time.time()
    n, rs, N = E.n, E.rs, a.walkers
    x, tau = np.resize(s['x'], (N, s['x'].shape[1])), float(s['tau'])
    if a.random:
        x = (rng.random((N, n, E.dim)) * E.cell.box).reshape(N, -1) * rs
        l0, t, plain, l = E.run(p, s['x'][:512], 0)[0], 0.002 * rs**2, 0, None
        while plain < a.plain and (l is None or (l < l0.min() - 3 * l0.std()).any()):
            x, l, ac = E.sample(p, x, t, 20, rng.integers(2**62), drift=0)
            t *= np.exp(ac - 0.4)
            plain += 20
            if plain % 200 == 0:
                print('%d plain moves: log psi - mean: lowest %.0f, median %.1f, acceptance %.2f, t %.0f' % (plain, l.min() - l0.mean(), np.median(l) - l0.mean(), ac, time.time() - T0), flush=True)
        print('plain moves %d, walkers still far below %d, highest log psi - largest ordinary one %.1f' % (plain, (l < l0.min() - 3 * l0.std()).sum(), l.max() - l0.max()), flush=True)
    for i in range(a.burn // 10):
        x, _, ac = E.sample(p, x, tau, 10, rng.integers(2**62))
        tau *= np.exp(1.0 * (ac - 0.6))
    e = []
    while len(e) * N < a.samples:
        x, _, ac = E.sample(p, x, tau, a.moves, rng.integers(2**62))
        x, _, _ = E.sample(p, x, tau / 8, 10, rng.integers(2**62), drift=0)  # out of places right next to a zero of psi
        e.append(E.energy(p, x)[0] / n * 1e6)
        if len(e) % 8 == 0:
            m = np.array(e).mean(0)
            print('%d samples %.2f +- %.2f, spread %.1f, acceptance %.2f, t %.0f' % (len(e) * N, m.mean(), m.std(ddof=1) / N**0.5, np.std(e), ac, time.time() - T0), flush=True)
    e = np.array(e)
    m = e.mean(0)  # walkers are independent
    out = dict(energy=m.mean(), error=m.std(ddof=1) / N**0.5, spread=float(np.std(e)), samples=e.size, walkers=N, burn=a.burn, moves=a.moves, random=a.random, plain=plain if a.random else 0, first_half=e[: len(e) // 2].mean(), second_half=e[len(e) // 2 :].mean(), lowest=e.min(), highest=e.max(), seconds=time.time() - T0)
    json.dump(out, open(a.out, 'w'), indent=1)
    print('E %.2f +- %.2f uHa per electron, %d samples; halves %.2f and %.2f; lowest and highest %.0f %.0f' % (out['energy'], out['error'], e.size, out['first_half'], out['second_half'], e.min(), e.max()))
