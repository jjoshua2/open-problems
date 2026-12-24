import os, sys, numpy as np
sys.argv = ['x', '10', '/tmp/none5.npz', '0', 'ci/ci_rs10.npz', '112']
os.environ["INIT"] = "ck/start10_112.npz"; os.environ["THREE"] = "1"; os.environ["CHUNK"] = "32"; os.environ["DAMP"] = "0.03"
src = open('train4.py').read().split('if os.path.exists(out) and')[0]
exec(src)
d = np.load('/tmp/dbg5.npz'); X = d['X']; th = jnp.asarray(d['th'])
O = np.asarray(O_b(th, X)); Oc = O - O.mean(0); sc = Oc.std(0)
E = np.asarray(E_b(th, X)[0])
for nme in sorted(set(NAMES)):
    m = NAMES == nme
    print(nme, 'stdO', np.array2string(sc[m], precision=2), 'val', np.array2string(np.asarray(th)[m], precision=3))
# correlation of fv/ft columns with others
Os = Oc / np.where(sc > 0, sc, 1)
act = (MASK > 0) & (NAMES != 'fs')
idx = np.where(act)[0]
Cm = np.corrcoef(Os[:, idx].T)
for i in idx:
    if NAMES[i] in ('fv', 'ft'):
        cc = [(round(float(np.corrcoef(Os[:, i], Os[:, j])[0, 1]), 3), NAMES[j], j) for j in idx if j != i]
        cc.sort(key=lambda t: -abs(t[0]))
        print(NAMES[i], i, 'top corr', cc[:3])
