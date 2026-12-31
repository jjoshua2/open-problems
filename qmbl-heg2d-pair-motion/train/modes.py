"""which numbers make the soft modes of remain.py's output:  python modes.py out.npz [how many]"""

import sys, numpy as np

z = np.load(sys.argv[1])
top = int(sys.argv[2]) if len(sys.argv) > 2 else 15
w, V, gm, sig, sc, unit = z['w'], z['V'].astype(float), z['gm'], z['sig'], z['sc'], float(z['unit'])
keys, sizes = [str(k) for k in z['keys']], z['sizes']
fam = np.repeat(np.arange(len(keys)), sizes)
gain = gm**2 / np.maximum(w, 0.05 * unit)
print('modes with energy below 0.3 units: %d' % (w < 0.3 * unit).sum())
for i in np.argsort(-gain)[:top]:
    v = V[:, i] ** 2  # numbers scaled by their own spread
    s = np.array([v[fam == j].sum() for j in range(len(keys))]) / v.sum()
    o = np.argsort(-s)[:6]
    print(
        'gain %.3e Ha  energy %6.2f units  force/noise %6.1f   size %.2f  ' % (gain[i], w[i] / unit, abs(gm[i]) / sig[i], np.sqrt(V[:, i] @ V[:, i])),
        '  '.join('%s %.2f' % (keys[j], s[j]) for j in o),
    )
# one family at a time: what would a step along it alone gain?  force on family
