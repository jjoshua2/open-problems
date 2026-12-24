"""Fit a quadratic response model of E(theta) and S2(theta) on reweighting data using random small theta samples,
then locate the energy minimum and the S2=0 manifold point of lowest energy."""
import sys, json, numpy as np, rwanal as A

def design(U):
    n, p = U.shape
    cols = [np.ones(n)] + [U[:, i] for i in range(p)]
    for i in range(p):
        for j in range(i, p): cols.append(U[:, i] * U[:, j])
    return np.array(cols).T

def fit_quad(U, y):
    D = design(U); c, *_ = np.linalg.lstsq(D, y, rcond=None); return c

def unpack(c, p):
    a0 = c[0]; g = c[1:1 + p]; H = np.zeros((p, p)); k = 1 + p
    for i in range(p):
        for j in range(i, p):
            H[i, j] += c[k] / (1 if i == j else 2); H[j, i] = H[i, j]; k += 1
    return a0, g, H

def val(c, p, u):
    a0, g, H = unpack(c, p); return a0 + g @ u + u @ H @ u

if __name__ == '__main__':
    name, path = sys.argv[1], sys.argv[2]
    R = A.load(path, name); nf = R['F'].shape[1]; scale = 1.0 / np.maximum(R['F'].std(0), 1e-9)
    rng = np.random.default_rng(0); npts = int(sys.argv[3]) if len(sys.argv) > 3 else 400
    U = []; Es = []; Ss = []
    for t in range(npts):
        u = rng.normal(0, 0.12, nf) if t else np.zeros(nf)
        o = A.evaluate(R, u * scale)
        if o['ess'] < 0.6: continue
        U.append(u); Es.append(o['E_uhae']); Ss.append(o['S2'])
    U = np.array(U); Es = np.array(Es); Ss = np.array(Ss)
    cE = fit_quad(U, Es); cS = fit_quad(U, Ss)
    pE = np.array([val(cE, nf, u) for u in U]); pS = np.array([val(cS, nf, u) for u in U])
    print(name, 'points', len(U), 'quad fit rms E %.2f uHa/e, S2 %.4f' % (np.sqrt(np.mean((pE - Es) ** 2)), np.sqrt(np.mean((pS - Ss) ** 2))))
    a0, g, H = unpack(cE, nf); s0, gs, Hs = unpack(cS, nf)
    # energy minimum
    try:
        umin = -0.5 * np.linalg.solve(H + 1e-9 * np.eye(nf), g)
    except Exception as e:
        umin = np.zeros(nf)
    for lab, u in [('E-min', umin)]:
        o = A.evaluate(R, u * scale)
        print(f'  {lab}: model |u| {np.linalg.norm(u):.3f}  dE {o["dE_uhae"]:+.1f} +- {o["dE_err"]:.1f}  S2 {o["S2"]:+.3f} +- {o["S2_err"]:.3f}  ESS {o["ess"]:.2f}  theta {np.round(u * scale, 5)}')
    # minimize S2^2 + penalty? scan along gradient of S2: points where S2 model = target
    from scipy.optimize import minimize
    res = {}
    for target in [0.0]:
        def f(u): return val(cE, nf, u) + 1e3 * max(0, np.linalg.norm(u) - 1.5) ** 2
        cons = {'type': 'eq', 'fun': lambda u: val(cS, nf, u) - target}
        r = minimize(f, np.zeros(nf), constraints=cons, method='SLSQP', options=dict(maxiter=500, ftol=1e-6))
        u = r.x; o = A.evaluate(R, u * scale)
        print(f'  S2->{target}: success {r.success} model S2 {val(cS, nf, u):+.3f} |u| {np.linalg.norm(u):.3f}  dE {o["dE_uhae"]:+.1f} +- {o["dE_err"]:.1f}  S2 {o["S2"]:+.3f} +- {o["S2_err"]:.3f}  ESS {o["ess"]:.2f}  theta {np.round(u * scale, 5)}')
        res['s2zero'] = dict(theta=list(map(float, u * scale)), eval=o)
    # lowest achievable |S2| within |u|<=1.5 (model)
    r = minimize(lambda u: val(cS, nf, u) ** 2, np.zeros(nf), constraints={'type': 'ineq', 'fun': lambda u: 1.5 - np.linalg.norm(u)}, method='SLSQP')
    u = r.x; o = A.evaluate(R, u * scale)
    print(f'  min |S2|: model S2 {val(cS, nf, u):+.3f} |u| {np.linalg.norm(u):.3f}  dE {o["dE_uhae"]:+.1f} +- {o["dE_err"]:.1f}  S2 {o["S2"]:+.3f} +- {o["S2_err"]:.3f}  ESS {o["ess"]:.2f}  theta {np.round(u * scale, 5)}')
    res['emin'] = dict(theta=list(map(float, umin * scale)), eval=A.evaluate(R, umin * scale))
    res['minS2'] = dict(theta=list(map(float, u * scale)), eval=o)
    o = A.evaluate(R, np.zeros(nf)); print(f'  base: E {o["E_uhae"]:.1f} +- {o["E_err"]:.1f}  S2 {o["S2"]:+.3f} +- {o["S2_err"]:.3f}')
    json.dump(res, open(f'../out/resp_{name}.json', 'w'), indent=1, default=float)
