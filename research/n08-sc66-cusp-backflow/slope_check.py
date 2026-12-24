from common import *
out = {}
for rs in (1, 5):
    apply, p, L = load_state(rs)
    Lc = L / 2
    q = project(p, L)
    a = p["eta_par"]
    d = dict(L=L, Lc=Lc,
        eta_par=a.tolist(),
        eta_par_proj=q["eta_par"].tolist(),
        analytic_slope=float(3 * Lc**2 * a[0] - Lc**3 * a[1]),
        fd_slope=float(eta_slope0(a, L)),
        analytic_slope_proj=float(3 * Lc**2 * q["eta_par"][0] - Lc**3 * q["eta_par"][1]),
        fd_slope_proj=float(eta_slope0(q["eta_par"], L)),
        eta0=float(-Lc**3 * a[0]), eta0_proj=float(-Lc**3 * q["eta_par"][0]),
        eta_anti_fd_slope=float(eta_slope0(p["eta_anti"], L)),
    )
    s = d["analytic_slope"]; e0 = d["eta0"]
    d["added_like_slope"] = 2 * s / (1 + 2 * e0)
    d["added_over_correct"] = d["added_like_slope"] / 0.25
    d["ratio_a1_over_a0"] = float(a[1] / a[0]); d["constraint_6_over_L"] = 6 / L
    out[rs] = d
    print(rs, json.dumps({k: v for k, v in d.items() if not isinstance(v, list)}, indent=1))
json.dump(out, open("results_slope_eta.json", "w"), indent=1)
