# Constrained stochastic-reconfiguration refit on stored samples of the UNCONSTRAINED baseline.
# usage: refit.py rs nsamples nsteps step
# Constraint kept exact: eta_par[1] = (6/L) eta_par[0]. Parameterisation: free vector phi with
# theta = theta_c + M phi, M maps phi -> theta with column for eta_par a0 also adding (6/L) to a1, and a1 dropped.
from energy import *
from deriv import *
import sys, glob, time
rs = int(sys.argv[1]); nsamp = int(sys.argv[2]); nsteps = int(sys.argv[3]); step = float(sys.argv[4])
apply, p, L = load_state(rs)
base = {k: np.asarray(v) for k, v in np.load(f"params/rs{rs}_base.npz").items()}
proj = {k: np.asarray(v) for k, v in np.load(f"params/rs{rs}_proj.npz").items()}
ev = make_eval(apply, rs, L, chunk=int(os.environ.get("CHUNK", 2)))
gd = make_derivs(apply, p)
files = sorted(glob.glob(f"runs/rs{rs}_base_uniform/block*.npz"))
Xs = np.concatenate([np.load(f)["X"].reshape(-1, 198) for f in files])
# thin: take every sweep index spaced, and subsample evenly
idx = np.linspace(0, len(Xs) - 1, min(nsamp, len(Xs))).astype(int)
X = Xs[idx]
print("samples", len(X), "from", len(files), "blocks", flush=True)
th_p = pack(proj)
# mapping
M = np.eye(36)
col_a0 = 16
M[17, 16] = 6.0 / L
keep = [i for i in range(36) if i != 17]
M = M[:, keep]          # 36 x 35
def theta_of(phi):
    return th_p + M @ phi
# check constraint of start
a = proj["eta_par"]; print("proj a1 - 6a0/L =", a[1] - 6 * a[0] / L)
out = dict(rs=rs, nsamp=len(X), steps=[])
phi = np.zeros(35)
lp_b = np.asarray(apply(base, X)[1])
Eb = ev(base, X)
for it in range(nsteps + 1):
    th = theta_of(phi)
    q = unpack(th, p)
    a = q["eta_par"]; cerr = a[1] - 6 * a[0] / L
    o = ev(q, X)
    lq = o["lp"]
    lw = 2 * (lq - lp_b)
    lw -= lw.max(); w = np.exp(lw); w /= w.sum()
    ess = 1.0 / np.sum(w ** 2)
    Erw = np.sum(w * o["E"])
    # paired difference vs baseline on same samples, reweighted: estimator of <E>_q - <E>_b
    diff = Erw - Eb["E"].mean()
    rec = dict(step=it, constraint_err=float(cerr), E_reweighted_per_e=float(Erw / N), E_base_per_e=float(Eb["E"].mean() / N),
               diff_uHa_per_e=float(diff / N * 1e6), ess=float(ess), ess_frac=float(ess / len(X)),
               E_direct_mean_on_base_samples=float(o["E"].mean() / N), phi=phi.tolist(), theta=th.tolist())
    out["steps"].append(rec)
    print(json.dumps({k: v for k, v in rec.items() if k not in ("phi", "theta")}), flush=True)
    json.dump(out, open(f"results_refit_rs{rs}_big.json", "w"), indent=1)
    np.savez(f"params/rs{rs}_refitbig_step{it}.npz", **q)
    if it == nsteps:
        break
    O = np.asarray(gd(jnp.asarray(th), X)) @ M       # (n, 35)
    E = o["E"]
    wm = w
    Om = np.sum(wm[:, None] * O, 0); Em = np.sum(wm * E)
    dO = O - Om
    S = (wm[:, None] * dO).T @ dO
    F = -2.0 * np.sum(wm[:, None] * dO * (E - Em)[:, None], 0)   # negative gradient of energy
    # scale-invariant regularisation
    dg = np.sqrt(np.diag(S)) + 1e-12
    Sn = S / np.outer(dg, dg)
    lam = 1e-2
    dphi_n = np.linalg.solve(Sn + lam * np.eye(35), F / dg)
    dphi = dphi_n / dg
    # limit step size
    mx = np.max(np.abs(M @ dphi))
    scale = min(1.0, step / mx) if mx > 0 else 1.0
    phi = phi + scale * dphi
    print("  step size", scale, "max dtheta", mx, flush=True)
