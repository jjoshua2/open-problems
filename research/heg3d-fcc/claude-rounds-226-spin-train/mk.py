# train_sw.py = train.py of qmbl-gas-rounds-spin (c964ac0d) with spin exchanges in the sampler, the double engine, D in the log and more frequent saves
src=open('/home/claude/rold/qmbl-gas-rounds-spin/train/train.py').read()
def rep(a,b):
    global src
    assert src.count(a)==1,(src.count(a),a); src=src.replace(a,b)
rep("from engine import *","import sys\nsys.path[:0] = ['/home/claude/rold/qmbl-gas-rounds-spin/train']\nfrom engine import *")
rep("E, rng, T0 = Engine(inst, p), ","E, rng, T0 = Engine(inst, p, 'double'), ")
rep("    ap.add_argument('--seed', type=int, default=0)\n","    ap.add_argument('--seed', type=int, default=0)\n    ap.add_argument('--swaps', type=int, default=40)\n    ap.add_argument('--low', type=int, default=0, help='walkers that start with separated spins')\n")
rep("        tau *= np.exp(1.5 * (ac - 0.6))\n        return ac\n","""        tau *= np.exp(1.5 * (ac - 0.6))
        la, w, c = E.run(p, x)[0], np.arange(N), 0.0
        for _ in range(a.swaps):  # exchange a random up and a random down electron: symmetric proposal, accepted on |psi|^2
            i, j = rng.integers(E.nup, size=N), rng.integers(E.nup, n, size=N)
            y = x.reshape(N, n, 3).copy()
            y[w, i], y[w, j] = y[w, j].copy(), y[w, i].copy()
            y = y.reshape(N, -1)
            l = E.run(p, y)[0]
            k = np.log(rng.random(N)) < 2 * (l - la)
            x[k], la[k] = y[k], l[k]
            c += k.mean() / a.swaps
        move.swap = c
        return ac

    A = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float) * (4 * np.pi / 3 * n * rs**3 / 2) ** (1 / 3)
    Ai, sh = np.linalg.inv(A), np.array(list(itertools.product((-1, 0, 1), repeat=3))) @ A
    iu, sp = np.triu_indices(n, 1), np.arange(n) < E.nup
    same = (sp[:, None] == sp[None])[iu]

    def order(x):  # D = opposite minus same spin pairs within 2 rs
        o = []
        for r in x.reshape(-1, n, 3):
            d = (r[:, None] - r[None])[iu]
            d = d - np.round(d @ Ai) @ A
            m = np.where(np.linalg.norm(d, axis=1) < 4 * rs)[0]
            m = m[np.min([np.linalg.norm(d[m] + v, axis=1) for v in sh], 0) < 2 * rs]
            o.append(float((~same[m]).sum()) - same[m].sum())
        return np.array(o)
""")
rep("        move(10)\n    print(","        move(10)\n        q = order(x)\n        print('burn D %.0f sd %.0f swap %.2f t %.0f' % (q.mean(), q.std(), move.swap, time.time() - T0), flush=True)\n    print(")
rep("        med = np.median(e)\n","        dn = order(x)\n        med = np.median(e)\n")
rep("            f'{it} E {log[-1][0]:.2f}","            f'D {dn.mean():.0f} sd {dn.std():.0f} corr {np.corrcoef(dn[ok], e[ok])[0, 1]:.2f} swap {move.swap:.2f} | '\n            f'{it} E {log[-1][0]:.2f}")
rep("if it % 10 == 9 or it","if it % 3 == 2 or it")
open('train_sw.py','w').write(src)
