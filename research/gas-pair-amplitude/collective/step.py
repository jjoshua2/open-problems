"""One training step in the collective changes of a cell: new state = state + sum of x_m change_m.

Energy change (-2 b.x + x.K.x), b = -cov(O, E_L) from engine/matrices. K is the noiseless curvature of curvature.py, its rows scaled so that the diagonal is the measured one; a share of 35%
follows the overlaps instead, sqrt(e_i e_j) S_ij with e_i = K_ii / S_ii, because directions that change no pair amplitude cost nothing in curvature.py although the state does change.

usage: step.py force-file state.txt changes.txt out.txt [ridge]     force-file: name without ending; reads .txt, .bin (engine/matrices) and .npy (curvature.py)
ridge: price of a change of 100%, uHa per electron"""
import sys

import numpy as np

SHARE = .35


def load(f, blocks=16):
    lines = open(f + '.txt').read().split('\n')
    head = lines[0].split()                                                     # "# E energy error var/N variance samples n"
    names = [l.split()[0] for l in lines[1:] if l]
    m = len(names)
    a = np.fromfile(f + '.bin')
    half = a[:4 * m * m].reshape(2, 2, m, m)                                    # S and K, each from the two halves of the walkers
    lattice, up, rs = f.split('fo_')[-1].split('_')[:3]
    return dict(name='_'.join((lattice, up, rs)), names=names, lattice=lattice, N=2 * int(up), rs=float(rs), S=half[0].mean(0), measured=half[1], b=-a[4 * m * m:].reshape(blocks, m),
                E=float(head[2]), err=float(head[3]), n=float(head[7]), theory=np.load(f + '.npy'))


def add_curvature(cells):
    """K of every cell; the measured diagonal is noisy, so its ratio to theory is the median over all cells of the same density"""
    for rs in {d['rs'] for d in cells}:
        same = [d for d in cells if d['rs'] == rs]
        ratio = {}
        for d in same:
            for i, n in enumerate(d['names']):
                if d['theory'][i, i] > 0:
                    ratio.setdefault(n, []).append(d['measured'][:, i, i].mean() / d['theory'][i, i])
        for d in same:
            z = np.sqrt([np.clip(np.median(ratio.get(n, [1.])), .3, 1.3) for n in d['names']])
            K = d['theory'] * np.outer(z, z)
            e = np.sqrt(np.maximum(np.diag(K), 0) / np.maximum(np.diag(d['S']), 1e-300))
            d['K'] = (1 - SHARE) * K + SHARE * d['S'] * np.outer(e, e)
            np.fill_diagonal(d['K'], np.diag(K))
    return cells


def solve(d, ridge):
    """the step x, its forecast, and the gain that the step from one half of the walkers has on the other half (uHa per electron)"""
    unit = 1e6 / d['N']
    H = d['K'] + np.eye(len(d['names'])) * ridge / unit
    b = d['b'].mean(0)
    x = np.linalg.solve(H, b)
    test = 0
    for one, two in ((d['b'][:8], d['b'][8:]), (d['b'][8:], d['b'][:8])):
        y = np.linalg.solve(H, one.mean(0))
        test += .5 * (-2 * y @ two.mean(0) + y @ d['K'] @ y) * unit
    return x, (-2 * b @ x + x @ d['K'] @ x) * unit, test


def move(state, changes, x, out, note):
    """writes state + sum of x[name] * change[name]"""
    p, head = {}, []
    for l in open(state):
        if l[0] in 'UYSTL3':
            w = l.split()
            p[tuple(w[:-1])] = float(w[-1])
        else:
            head.append(l.rstrip())
    for block in open(changes).read().split('mode ')[1:]:
        name, *lines = block.strip().split('\n')
        for w in map(str.split, lines):
            p[tuple(w[:-1])] = p.get(tuple(w[:-1]), 0.) + x[name] * float(w[-1])
    open(out, 'w').write('\n'.join(head) + note + '\n' + ''.join(' '.join(k) + ' %.10g\n' % v for k, v in p.items()))


if __name__ == '__main__':
    d = add_curvature([load(sys.argv[1])])[0]
    x, forecast, test = solve(d, float(sys.argv[5]) if len(sys.argv) > 5 else 10.)
    move(sys.argv[2], sys.argv[3], dict(zip(d['names'], x)), sys.argv[4], ', one step in %d collective changes' % len(x))
    print('%s E %.7f +- %.7f, forecast %.1f uHa per electron, by halves %.1f, largest changes:' % (d['name'], d['E'], d['err'], forecast, test),
          ' '.join('%s %.2f' % (n, a) for n, a in sorted(zip(d['names'], x), key=lambda z: -abs(z[1]))[:12]))
