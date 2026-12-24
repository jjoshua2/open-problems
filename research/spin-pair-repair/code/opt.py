"""Optimize the spin pair-factor correction: (a) energy minimum, (b) |<S^2>| minimum with ESS guard.
Uses half A of the configs for fitting and half B for evaluation (chains split), plus the full set."""
import sys, json, numpy as np, rwanal as A
from scipy.optimize import minimize

def subset(R, mask):
    Q = dict(R)
    for k in ['l0', 'E0', 'G0', 'F', 'GF', 'LF', 's0', 'ssw', 'lsw', 'Fsw', 'chains', 'x', 'V', 'rat0']:
        Q[k] = R[k][mask]
    return Q

def opt(R, scale, mode, essmin=0.5, maxit=400):
    nf = R['F'].shape[1]
    def fun(u):
        th = u * scale; o = A.evaluate(R, th)
        if o['ess'] < essmin: return 1e6
        return o['E_uhae'] if mode == 'E' else o['S2'] ** 2 * 1e4
    best = None
    for st in [np.zeros(nf)]:
        r = minimize(fun, st, method='Nelder-Mead', options=dict(maxiter=maxit, xatol=1e-3, fatol=1e-2, adaptive=True))
        if best is None or r.fun < best.fun: best = r
    return best.x * scale

if __name__ == '__main__':
    name = sys.argv[1]; path = sys.argv[2]; out = sys.argv[3] if len(sys.argv) > 3 else None
    R = A.load(path, name); nf = R['F'].shape[1]
    scale = 1.0 / np.maximum(R['F'].std(0), 1e-9)
    ch = R['chains']; half = np.unique(ch); half = half[: len(half) // 2]
    mA = np.isin(ch, half); RA, RB = subset(R, mA), subset(R, ~mA)
    res = {'name': name, 'fnames': R['fnames']}
    for mode in ['E', 'S2']:
        th = opt(RA, scale, mode)
        res[mode] = dict(theta=list(map(float, th)), fitA=A.evaluate(RA, th), evalB=A.evaluate(RB, th), all=A.evaluate(R, th))
        for part in ['fitA', 'evalB', 'all']:
            o = res[mode][part]
            print(f'{name} opt-{mode} {part}: dE {o["dE_uhae"]:+.1f} +- {o["dE_err"]:.1f} uHa/e  E {o["E_uhae"]:.1f}  S2 {o["S2"]:+.3f} +- {o["S2_err"]:.3f} (base {o["S20"]:+.3f} +- {o["S20_err"]:.3f}) ESS {o["ess"]:.2f}', flush=True)
        print('   theta', np.round(th, 5), flush=True)
    o = A.evaluate(R, np.zeros(nf)); print(f'{name} base all: E {o["E_uhae"]:.1f} +- {o["E_err"]:.1f} S2 {o["S2"]:+.3f} +- {o["S2_err"]:.3f}')
    if out: json.dump(res, open(out, 'w'), indent=1, default=float)
