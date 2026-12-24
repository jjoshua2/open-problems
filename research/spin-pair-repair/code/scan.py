"""Scan / optimize the spin pair-factor correction theta on reweighting data."""
import sys, json, numpy as np, rwanal as A
from scipy.optimize import minimize

def summarize(o):
    return 'E %+.1f +- %.1f uHa/e (E0 %.1f +- %.1f)  dE %+.1f +- %.1f  ESS %.2f  S2 %.3f +- %.3f (S20 %.3f +- %.3f) med %.2f' % (
        o['E_uhae'], o['E_err'], o['E0_uhae'], o['E0_err'], o['dE_uhae'], o['dE_err'], o['ess'], o['S2'], o['S2_err'], o['S20'], o['S20_err'], o['S2_median'])

def objective_energy(R, n):
    def f(th):
        o = A.evaluate(R, th); return o['E_uhae'] if o['ess'] > 0.3 else 1e9
    return f

if __name__ == '__main__':
    name = sys.argv[1]; path = sys.argv[2]
    R = A.load(path, name); nf = R['F'].shape[1]
    print(name, 'features', R['fnames'], 'nconf', len(R['E0']))
    print('theta=0:', summarize(A.evaluate(R, np.zeros(nf), clip=10)))
    # scale: typical feature change
    sd = R['F'].std(0); print('feature sd', np.round(sd, 3))
    res = {}
    # 1D scans along single features
    for k in range(nf):
        line = []
        for t in [-0.3, -0.1, -0.03, 0.03, 0.1, 0.3]:
            th = np.zeros(nf); th[k] = t / max(sd[k], 1e-9) * 1.0
            o = A.evaluate(R, th); line.append((round(th[k], 4), round(o['dE_uhae'], 1), round(o['S2'], 3), round(o['ess'], 2)))
        print(f'  {R["fnames"][k]:8s}', line)
