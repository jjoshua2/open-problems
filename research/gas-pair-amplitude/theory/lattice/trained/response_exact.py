"""exact fit of the two-body response on the trained 4x4 state: exresp.py U  -> rs_U.npy (state), prints what it closes"""
import sys, time, numpy as np
U = float(sys.argv[1]); sys.path.insert(1, '/home/user/rt2'); sys.argv = [sys.argv[0], '%g' % U, '0']
sys.path.append('/home/user/open-problems/research/gas-pair-amplitude/theory/lattice')
import fit, lfit, ppf, prf, cbf, ed
from train_exact import X as CONF
t = time.time(); st, _ = cbf.load('tr_%g.npz' % U); M = np.load('tr_%g.npy' % U); ps = ppf.State(st, ppf.slater(st.Phi)); R = prf.Resp(ps); fit.L = 16; nc = R.ncl
l, s = st.evaluate(CONF[:2000], eloc=False)[1:3]; f, _, _, *r = R.feat(CONF[:2000], h=False); print('channels', f.shape, 'classes', nc, '%.2f ms each' % ((time.time() - t) / 2), flush=True)
m = f.shape[1] // nc // 128; lab, n = lfit.groups(1, nc, ch=lfit.NM); lab = lab.reshape(nc, 6, 128)[:, :m].ravel(); A = np.empty((n, len(CONF)), np.float32); psi = M.ravel(); bs = 20000
for a in range(0, len(CONF), bs):
    f = R.feat(CONF[a:a + bs], h=False)[0]; g = fit.reduce(f, lab, n); g[(abs(psi[a:a + bs]) < 1e-9) | ~np.isfinite(g).all(1)] = 0; A[:, a:a + bs] = (g * psi[a:a + bs, None]).T
    if a == 0: print('reduced', n, '%.0f s for the first %d' % (time.time() - t, bs), flush=True)
np.save('/tmp/A_%g.npy' % U, A); print('%.0f s' % (time.time() - t), 'finite', np.isfinite(A).all(), 'largest', abs(A).max(), flush=True)
