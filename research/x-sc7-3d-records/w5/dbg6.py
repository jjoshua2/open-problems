import os, sys, numpy as np
sys.argv = ['x', '10', '/tmp/none5.npz', '0', 'ci/ci_rs10.npz', '112']
os.environ["INIT"] = "ck/start10_112.npz"; os.environ["THREE"] = "1"; os.environ["CHUNK"] = "32"; os.environ["DAMP"] = "0.03"
src = open('train4.py').read().split('if os.path.exists(out) and')[0]
exec(src)
d = np.load('/tmp/dbg5.npz'); dt = d['dt']; X = d['X']; th = jnp.asarray(d['th'])
lp0 = np.asarray(LP_b(th, X)); E0, _ = E_b(th, X); E0 = np.asarray(E0)
def ev(al, dd, lab):
    th2 = th + al * jnp.asarray(dd); lp2 = np.asarray(LP_b(th2, X)); E2 = np.asarray(E_b(th2, X)[0])
    lw = 2 * (lp2 - lp0); lw -= lw.max(); w = np.exp(lw); ess = w.sum()**2 / (len(w) * (w*w).sum())
    print(lab, al, 'dlp std %.4f' % np.std(lp2 - lp0), 'E %.1f sd %.0f' % (E2.mean(), E2.std()), 'Erw %.1f ess %.3f' % ((w*E2).sum()/w.sum(), ess), flush=True)
print('E0', E0.mean())
for al in (1e-5, 3e-5, 1e-4, 3e-4): ev(al, dt, 'full')
# three-body only
m3 = np.isin(NAMES, ['fv', 'ft', 'f0']).astype(float)
for al in (1e-5, 1e-4, 1e-3, 1e-2): ev(al, dt * m3, 'three')
for al in (0.001, 0.003, 0.01, 0.03): ev(al, dt * (1 - m3), 'other')
