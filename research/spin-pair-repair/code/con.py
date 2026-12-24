"""Constrained refits on reweighting data (scaled coordinates u = theta * sd(F)):
  E-min  : minimize E(theta) inside a trust region (ESS >= essmin and |u| <= umax)
  S2-min : minimize <S^2>^2 subject to ESS >= essmin, |u| <= umax
  E|S2=0 : minimize E subject to <S^2> = 0, ESS >= essmin
Splits chains into halves A/B: fit on A, evaluate on B, and report all."""
import sys, json, numpy as np, rwanal as A
from scipy.optimize import minimize
from opt import subset

def run(R, essmin=0.7, umax=1.0):
    nf = R['F'].shape[1]; scale = 1.0 / np.maximum(R['F'].std(0), 1e-9)
    cache = {}
    def ev(u):
        if np.linalg.norm(u) > 1.5 * umax: return dict(E_uhae=1e6 + np.linalg.norm(u), ess=0.0, S2=1e3)
        key = tuple(np.round(u, 10))
        if key not in cache: cache[key] = A.evaluate(R, u * scale)
        return cache[key]
    cons = [{'type': 'ineq', 'fun': lambda u: ev(u)['ess'] - essmin}, {'type': 'ineq', 'fun': lambda u: umax - np.linalg.norm(u)}]
    out = {}
    pen = lambda u: 1e4 * max(0.0, essmin - ev(u)['ess']) ** 1 * 10 + 1e4 * max(0.0, np.linalg.norm(u) - umax)
    r = minimize(lambda u: ev(u)['E_uhae'] + pen(u), np.zeros(nf), method='Nelder-Mead', options=dict(maxiter=1500, adaptive=True, xatol=1e-3, fatol=1e-2))
    out['Emin'] = r.x
    r = minimize(lambda u: ev(u)['S2'] ** 2, np.zeros(nf), method='SLSQP', constraints=cons, options=dict(maxiter=300, ftol=1e-8))
    out['S2min'] = r.x
    cons2 = cons + [{'type': 'eq', 'fun': lambda u: ev(u)['S2']}]
    r = minimize(lambda u: ev(u)['E_uhae'], np.zeros(nf), method='SLSQP', constraints=cons2, options=dict(maxiter=300, ftol=1e-3))
    out['Es2zero'] = r.x; out['Es2zero_ok'] = bool(r.success)
    return {k: (v * scale if isinstance(v, np.ndarray) else v) for k, v in out.items()}

if __name__ == '__main__':
    name, path = sys.argv[1], sys.argv[2]; essmin = float(sys.argv[3]) if len(sys.argv) > 3 else 0.7
    R = A.load(path, name)
    ch = R['chains']; uc = np.unique(ch); hA = uc[::2]
    mA = np.isin(ch, hA); RA, RB = subset(R, mA), subset(R, ~mA)
    res = {'name': name, 'essmin': essmin, 'fnames': R['fnames']}
    fits = run(RA, essmin)
    for k in ['Emin', 'S2min', 'Es2zero']:
        th = fits[k]; res[k] = {'theta': list(map(float, th))}
        for lab, Q in [('fitA', RA), ('evalB', RB), ('all', R)]:
            o = A.evaluate(Q, th); res[k][lab] = o
            print(f'{name} {k:8s} {lab:5s}: dE {o["dE_uhae"]:+7.1f} +- {o["dE_err"]:5.1f} uHa/e   S2 {o["S2"]:+.3f} +- {o["S2_err"]:.3f}  (base {o["S20"]:+.3f} +- {o["S20_err"]:.3f})  ESS {o["ess"]:.2f}', flush=True)
        print('    theta', np.array2string(np.asarray(th), precision=5), flush=True)
    print('   S2=0 solve success on A:', fits['Es2zero_ok'])
    json.dump(res, open(f'../out/con_{name}.json', 'w'), indent=1, default=float)
