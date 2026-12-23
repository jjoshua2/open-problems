"""Cross-fitted analysis for O-32 from bank_features.npz."""
import numpy as np, json
from scipy.optimize import minimize

d = np.load('/home/hatch/workspace/qmbl-o32-spin-fourier/bank_features.npz')
chain, E0, F, Acoef, Bmat, a, shells = d['chain'], d['E0'], d['F'], d['Acoef'], d['Bmat'], d['a'], d['shells']
COEF = 1e6/90.0**2*0.5/54

def e_reweight(c, idx, cols):
    Fc = F[np.ix_(idx, cols)] @ c
    dEl = -COEF*(Acoef[np.ix_(idx, cols)] @ c
                 + np.einsum('s,nst,t->n', c, Bmat[np.ix_(idx, cols, cols)], c))
    logw = 2*Fc; logw -= logw.max()
    w = np.exp(logw); w /= w.sum()
    ess = 1.0/np.sum(w**2)/len(idx)
    return float(w @ (E0[idx]+dEl)), float(ess)

def sr_step(M, E, lam_rel, trust=0.5):
    S=np.cov(M.T); cov=np.array([np.cov(M[:,i],E)[0,1] for i in range(M.shape[1])])
    c=-0.5*np.linalg.solve(S+lam_rel*np.diag(np.diag(S)), cov)
    sd=np.std(M@c)
    if sd>trust: c*=trust/sd
    return c

def fit_sz(idx, cols, ridge):
    return sr_step(F[np.ix_(idx,cols)], E0[idx], ridge)

def chain_jk_gain(c, idx, cols):
    """Held-out paired gain E(c)-E(0) with delete-chain jackknife SE."""
    chs = np.unique(chain[idx]); vals = []
    e_all, ess = e_reweight(c, idx, cols)
    gain_all = e_all - E0[idx].mean()
    for ch in chs:
        sub = idx[chain[idx] != ch]
        e, _ = e_reweight(c, sub, cols)
        vals.append(e - E0[sub].mean())
    vals = np.array(vals); n = len(vals)
    se = np.sqrt((n-1)*np.sum((vals-vals.mean())**2))
    return gain_all, se, ess

def sr_invariant(idx_fit, idx_test, cols):
    A=a[np.ix_(idx_fit,cols)]; E=E0[idx_fit]
    # choose damping by inner split quadratic gain
    ch=np.unique(chain[idx_fit]); inner=idx_fit[np.isin(chain[idx_fit],ch[::2])]
    inner_t=idx_fit[np.isin(chain[idx_fit],ch[1::2])]
    best=None
    for lam in [0.01,0.03,0.1,0.3,1.0,3.0]:
        c=sr_step(a[np.ix_(inner,cols)],E0[inner],lam)
        At=a[np.ix_(inner_t,cols)]; Et=E0[inner_t]
        gt=2*np.array([np.cov(At[:,i],Et)[0,1] for i in range(len(cols))])
        gain=float(gt@c + c@np.cov(At.T)@c)
        if best is None or gain<best[0]: best=(gain,lam)
    c=sr_step(A,E,best[1])
    At=a[np.ix_(idx_test,cols)]; Et=E0[idx_test]
    St=np.cov(At.T); gt=2*np.array([np.cov(At[:,i],Et)[0,1] for i in range(len(cols))])
    gain_pred=float(gt@c + c@St@c)
    chs=np.unique(chain[idx_test]); vals=[]
    for chh in chs:
        sub=idx_test[chain[idx_test]!=chh]
        As=a[np.ix_(sub,cols)]; Es=E0[sub]
        gs=2*np.array([np.cov(As[:,i],Es)[0,1] for i in range(len(cols))])
        vals.append(gs@c + c@St@c)
    vals=np.array(vals); n=len(vals)
    se=float(np.sqrt((n-1)*np.sum((vals-vals.mean())**2)))
    print('  invariant lam',best[1])
    return c,gain_pred,se,gt

out = {}
print('base E pinned (subset):', E0.mean(), 'chain SE',
      np.std([E0[chain == c].mean() for c in range(20)], ddof=1)/np.sqrt(20))
for name, cols in [('primary_s<=18', [i for i, s in enumerate(shells) if s <= 18]),
                   ('extended_s<=27', list(range(len(shells))))]:
    for form in ['sz', 'invariant']:
        gains = []
        for fold in [0, 1]:
            fit_idx = np.where(chain % 2 == fold)[0]
            test_idx = np.where(chain % 2 != fold)[0]
            if form == 'sz':
                # choose ridge by inner split of fit fold
                inner = fit_idx[chain[fit_idx] % 4 == fold]
                inner_test = fit_idx[chain[fit_idx] % 4 != fold]
                best = None
                for ridge in [0.01, 0.03, 0.1, 0.3, 1.0, 3.0]:
                    c_in = fit_sz(inner, cols, ridge)
                    for alpha in [0.125, 0.25, 0.5, 1.0]:
                        g_in, _, _ = chain_jk_gain(alpha*c_in, inner_test, cols)
                        if best is None or g_in < best[0]: best = (g_in, (ridge, alpha))
                c = best[1][1]*fit_sz(fit_idx, cols, best[1][0])
                gain, se, ess = chain_jk_gain(c, test_idx, cols)
                print(name, form, 'fold', fold, 'ridge', best[1],
                      'heldout gain %.3f +- %.3f ESS %.3f' % (gain, se, ess),
                      'c=', np.round(c, 3))
                gains.append((gain, se, ess, best[1], c.tolist()))
            else:
                c, gain, se, g = sr_invariant(fit_idx, test_idx, cols)
                print(name, form, 'fold', fold,
                      'SR-quad heldout gain %.3f +- %.3f' % (gain, se),
                      'c=', np.round(c, 3))
                gains.append((gain, se, None, None, c.tolist()))
        g = np.array([x[0] for x in gains]); se = np.array([x[1] for x in gains])
        pooled = float(np.sum(g/se**2)/np.sum(1/se**2))
        pooled_se = float(1/np.sqrt(np.sum(1/se**2)))
        print(name, form, 'POOLED gain %.3f +- %.3f' % (pooled, pooled_se))
        out[f'{name}_{form}'] = dict(folds=gains, pooled=pooled, pooled_se=pooled_se)
# per-shell gradients (all data, descriptive)
for form, M in [('sz', F), ('invariant', a)]:
    grads = []
    for i, s in enumerate(shells):
        cov = np.cov(M[:, i], E0)[0, 1]
        # chain jackknife
        vals = []
        for ch in range(20):
            sub = chain != ch
            vals.append(2*np.cov(M[sub, i], E0[sub])[0, 1])
        vals = np.array(vals)
        se = np.sqrt(19*np.sum((vals-vals.mean())**2))
        grads.append((int(s), float(2*cov), float(se), float(np.var(M[:, i]))))
    print(form, 'per-shell dE/dc:', [(s, round(g, 3), round(se, 3)) for s, g, se, v in grads])
    out[f'{form}_shell_gradients'] = grads
json.dump(out, open('/home/hatch/workspace/qmbl-o32-spin-fourier/results.json', 'w'), indent=1)
print('wrote results.json')
