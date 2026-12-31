"""python estimate.py COUNTS.log ...: times on common cards worked out from the counts of cost.py (its lines that begin with `json`), and minutes for one cell with the usual settings of run_cells.py:
25 training steps with 4,096 walkers, the checks (ramp, freeze, starts), 65,536 samples of our own sampler, one run of the verifier with 65,536 samples. An estimate, not a measurement; measure
with `python cost.py STATE.npz 64 time` and put the factors right.
    time = traffic / (0.6 x bandwidth) + operations / (0.3 x peak speed) + determinants (8/3 N^3 operations each with its inverse, 2/3 N^3 without, at SOLVE)
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import json
import sys

# bandwidth in TB/s, peak speed in single and double precision in TFlop/s, speed of batched factorisations in single and double precision (guesses)
CARDS = {'RTX 4090': (1.0, 82.0, 1.3, 0.25, 0.15), 'A100': (2.0, 19.5, 9.7, 0.25, 0.25)}
LAUNCH = 0.75e-3  # s for one log|psi| of all chains however few they are: some 150 small programs on the card, a guess
GATE = 256 * 15  # values of log|psi| from state.py for each coordinate in the verifier's gate `kinetic_paths` (reverse over reverse and finite differences on 256 samples); 15 is a guess (10 to 20)
STATE = 4e-6, 4.5e-6  # GB of traffic and GFlop of one such value in double precision, times n^2: counted at 216 and 512 electrons


def times(c, card, double=False):
    """milliseconds per walker of every function"""
    bw, f4, f8, s4, s8 = CARDS[card]
    out = {}
    for k in ('log', 'slope', 'scores', 'energy'):
        flops, traffic, _ = c[k]
        solve = (2 / 3 if k == 'log' and not c['lifts'] else 8 / 3) * sum(m**3 for m in c['dets']) / 1e12 / (s8 if double else s4)
        out[k] = 1e3 * ((2 if double else 1) * traffic / 1e3 / (0.6 * bw) + flops / 1e3 / (0.3 * (f8 if double else f4)) + solve)
    return out


def step(a):  # one training step per walker: 10 moves and 2 more between two uses, one for the curvature
    return 13 * a['slope'] + 2 * a['log'] + 2 * a['scores'] + a['energy']


def minutes(c, card, steps=25, walkers=4096, samples=65536, chains=128):
    """training, checks, our own sampling; of the verifier's run the moves, the local energies, and the kinetic energies that it works out itself"""
    a, b, n = times(c, card), times(c, card, True), c['n']
    burn, all_ = max(2000, 20 * n), lambda chains, t: max(chains * t / 1e3, LAUNCH)
    train = walkers * (steps * step(a) + 110 * a['slope'] + 20 * a['log']) / 1e3
    checks = burn * all_(256, a['log']) + 5120 * all_(252, b['log']) + (0 if c['lifts'] else walkers * (40 * b['slope'] + 2 * b['energy']) / 1e3)
    own = (samples * (11 * a['slope'] + a['energy']) + walkers * 200 * a['slope']) / 1e3
    bw, _, f8, _, s8 = CARDS[card]
    value = (STATE[0] / (0.6 * bw) + STATE[1] / (0.3 * f8)) * n**2 / 1e3 + 2 / 3 * sum(m**3 for m in c['dets']) / 1e12 / s8
    return [t / 60 for t in (train, checks, own, (burn + samples // chains * max(8, n)) * all_(chains, b['log']), samples * b['energy'] / 1e3, GATE * n * c['dim'] * value)]


if __name__ == '__main__':
    rows = {}
    for f in sys.argv[1:]:
        for v in open(f):
            if v.startswith('json '):  # a later line may count some of the functions anew
                c = json.loads(v[5:])
                rows.setdefault(tuple(c[k] for k in ('n', 'dim', 'size', 'rounds', 'slots', 'order', 'lifts')), {}).update(c)
    rows = sorted(rows.values(), key=lambda c: (c['dim'], c['n'], c['rounds']))
    name = lambda c: '%d, %dD, %s%s' % (c['n'], c['dim'], 'lifts' if c['lifts'] else 'crystal', ', %d rounds and D' % c['rounds'] if c['order'] else '')
    show = lambda *t, sep=' | ': sep.join('%.2g' % v if v < 10 else '%.0f' % v for v in t)
    print('per walker in single precision: GFlop / GB of traffic / MB of working memory')
    print('| Cell | numbers | neighbours | log psi | one move (gradient) | derivatives | local energy |\n|---|---:|---:|---:|---:|---:|---:|')
    for c in rows:
        print('| %s | %d | %s |' % (name(c), c['size'], 'all' if c['slots'] == c['n'] else c['slots']), ' | '.join(show(*c[k], sep=' / ') for k in ('log', 'slope', 'scores', 'energy')), '|')
    for card in CARDS:
        print(f'\n{card}: milliseconds per walker, then minutes for one cell, last hours')
        print('| Cell | one move | local energy | one training step | training | checks | our sampling | verifier: moves | its energies | its kinetic gate | all, hours |\n|---|' + '---:|' * 10)
        for c in rows:
            t, m = times(c, card), minutes(c, card)
            print(f'| {name(c)} | {show(t["slope"], t["energy"], step(t))} | {show(*m, sum(m) / 60)} |')
