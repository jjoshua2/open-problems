"""free linear fit of the paired response, saved with the state: pfitsave.py state.npz out.npz reg features.npz ..."""
import sys, numpy as np; sys.path.insert(1, '/home/user/rt2'); import fit, lfit, ppf, prf
st, d = ppf.load(sys.argv[1]); zs = [np.load(f) for f in sys.argv[4:]]; F, H_, e, ch = (np.concatenate([z[k] for z in zs]) for k in ('f', 'fh', 'e', 'ch')); L = int(zs[0]['L']); nc = int(zs[0]['ncl']); fit.L = L; reg = float(sys.argv[3]); m = F.shape[1] // nc // 128
lab, n = lfit.groups(1, nc, ch=lfit.NM); lab = lab.reshape(nc, 6, 128)[:, :m].ravel(); A, B = fit.reduce(F, lab, n), fit.reduce(H_, lab, n); E, s, w = fit.cv(A, B, e, ch, [reg], k=8); print('n', len(e), 'E0', e.mean() / L, 'gain', E, s, w)
mu, (c,) = fit.solve(A, B, e, [reg]); coef = np.where(lab >= 0, c[np.maximum(lab, 0)], 0.0); st.save(sys.argv[2], coef=coef, c0=1 - mu @ c, x=zs[-1]['x'], it=0)
