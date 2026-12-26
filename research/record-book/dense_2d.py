"""Targets for the small dense 2D gas cells (18, 26 and 42 electrons, rs up to 2) from their exact dense limit.

At fixed electron number E(rs) = E_HF(rs) + E2 + rs E3 + ..., with E2 and E3 finite sums over the cell's own waves (Hartree per electron).
E3 was computed at several cutoffs M (waves up to M k_min) with mp2.py and mp3.py of the thread "Improve dense 2D electron gas records"
(fork branch claude/project-thread-6ifxwq) and is extrapolated here in 1/M^2. The curve 1/ec = 1/E2 - (E3/E2^2) rs + c rs^2 keeps both limits exact.

c is set at one density by the best energy known (ANCHOR). It is an upper bound, so LEFT of the correlation energy is taken off first: about what a trained
state misses. For 26 electrons the anchor is at rs 0.5, because the published fixed-node energy at rs 1 looks 1.5 mHa too high: entry 216 lies that far below
the curve through it, and the size formula through five other energies says the same (gas2d.py).
The AFQMC energies of arXiv:1509.01219 are not used: they lie up to 12 mHa above states we now have."""
import csv

import numpy as np

from heg import hf

E2 = {18: -.139002, 26: -.186332, 42: -.155444}
E3 = {18: {14: .063520, 18: .064482}, 26: {14: .159552, 18: .161080}, 42: {14: .086801, 18: .089071}}
# electrons: (rs, energy). 18 and 26: entries 213 and 216 of another group, as stated there. 42: published fixed node (arXiv:1509.01219, Table I)
ANCHOR = {18: (1., -.2583819), 26: (.5, .7328629), 42: (1., -.2309)}
LEFT = .004                                                      # share of the correlation energy


def hartree_fock(n, rs):
    t, x, _ = hf(2, 'square', n, n // 2, n // 2)
    return t / rs ** 2 + x / rs


def third(n):
    m = np.array(sorted(E3[n]), float)
    return np.polyfit(m ** -2, [E3[n][int(k)] for k in m], 1)[-1]


def target(n, rs, left=LEFT):
    """energy per electron; left = share of the correlation energy that the anchor is assumed to miss"""
    e3, (r, e) = third(n), ANCHOR[n]
    ec = (e - hartree_fock(n, r)) * (1 + left)
    c = (1 / ec - 1 / E2[n] + e3 / E2[n] ** 2 * r) / r ** 2
    return hartree_fock(n, rs) + 1 / (1 / E2[n] - e3 / E2[n] ** 2 * rs + c * rs ** 2)


def rows():
    """(problem id, target, error, note): error = half the change if the anchor misses nothing or twice as much"""
    for n in E2:
        for rs in (.1, .5, 1., 2.):
            if n == 26 and rs >= 1:
                continue                                         # beyond the anchor: gas2d.py
            e = target(n, rs)
            yield 'HEG2D/square_%d_P_%d_%d_%g' % (n, n // 2, n // 2, rs), e, max(abs(target(n, rs, 0.) - e), .0002), 'exact dense limit through third order, joined to the best energy at rs %g' % ANCHOR[n][0]


if __name__ == '__main__':
    listed = {r['instance_id']: r for r in csv.DictReader(open('data/progress.csv'))}
    others = {r['instance_id']: r['energy'] for r in csv.DictReader(open('others.csv'))}
    for i, e, s, _ in rows():
        r = listed.get(i)
        print(i, 'target %.4f(%.4f)' % (e, s), 'listed %s, ours %s, another group %s' % (r['listed_energy'], r['our_energy'], others.get(i, '')) if r else '(not an open problem)')
    print('checks: published fixed node at rs 0.5: 18 0.5012(2), 26 0.7326(8), 42 0.5922(9); at rs 1: 18 -0.2580(1), 26 -0.1961(1)')
