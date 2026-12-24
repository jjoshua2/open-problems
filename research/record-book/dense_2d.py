"""Targets for the small dense 2D gas cells (18, 26 and 42 electrons, rs up to 2) from their exact dense limit.

At fixed electron number E(rs) = E_HF(rs) + E2 + rs E3 + ..., with E2 and E3 finite sums over the cell's own waves (Hartree per electron).
E3 was computed at several cutoffs M (waves up to M k_min) with mp2.py and mp3.py of the thread "Improve dense 2D electron gas records"
(fork branch claude/project-thread-6ifxwq) and is extrapolated here in 1/M^2. The curve 1/ec = 1/E2 - (E3/E2^2) rs + c rs^2 keeps both limits exact;
c is set by the published fixed-node energy at rs 1 (arXiv:1509.01219, Table I), which is an upper bound, so the targets are slightly high.
The same table's AFQMC values are not used: they lie up to 12 mHa above states we now have."""
import csv

import numpy as np

from heg import hf

E2 = {18: -.139002, 26: -.186332, 42: -.155444}
E3 = {18: {14: .063520, 18: .064482}, 26: {14: .159552, 18: .161080}, 42: {14: .086801, 18: .089071}}
FIXED_NODE = {18: (-.2580, .0001), 26: (-.1961, .0001), 42: (-.2309, .0002)}      # at rs 1


def hartree_fock(n, rs):
    t, x, _ = hf(2, 'square', n, n // 2, n // 2)
    return t / rs ** 2 + x / rs


def third(n):
    m = np.array(sorted(E3[n]), float)
    return np.polyfit(m ** -2, [E3[n][int(k)] for k in m], 1)[-1]


def target(n, rs, lower=0.):
    """energy per electron; lower = how far the exact energy at rs 1 is assumed to lie below the fixed-node one"""
    e3 = third(n)
    c = 1 / (FIXED_NODE[n][0] - lower - hartree_fock(n, 1.)) - 1 / E2[n] + e3 / E2[n] ** 2
    return hartree_fock(n, rs) + 1 / (1 / E2[n] - e3 / E2[n] ** 2 * rs + c * rs ** 2)


def rows():
    """(problem id, target, error, note): error = half the change if the fixed-node energy at rs 1 is 0.8 mHa too high"""
    for n in E2:
        for rs in (.1, .5, 1., 2.):
            e = target(n, rs, .0004)
            yield 'HEG2D/square_%d_P_%d_%d_%g' % (n, n // 2, n // 2, rs), e, max(abs(target(n, rs) - e), .0002), 'exact dense limit through third order, fixed node at rs 1'


if __name__ == '__main__':
    listed = {r['instance_id']: r for r in csv.DictReader(open('data/progress.csv'))}
    for i, e, s, _ in rows():
        r = listed.get(i)
        print(i, 'target %.4f(%.4f)' % (e, s), 'listed %s, ours %s' % (r['listed_energy'], r['our_energy']) if r else '(not an open problem)')
    print('checks: published fixed node at rs 0.5: 18 0.5012(2), 26 0.7326(8), 42 0.5922(9); new states of the dense thread: 18 0.49385(16), 26 0.7342(2), 42 0.5903(2)')
