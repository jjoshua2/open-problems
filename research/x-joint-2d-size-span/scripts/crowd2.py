"""Crowded-start / droplet check for a 2D joint state (research/joint-cells, fixed-node-26 smooth engine).

NE=N RS=rs python crowd2.py start out.json label

start: a shared file (joint8.npz, span18.npz ...) or `file:N@rs`, a state fitted to one cell, carried by the law.
Starts W chains per kind: ordinary uniform, squeezed towards the centre (0.3, 0.5, 0.7 of the cell), half the electrons
in a clump, and one tight droplet (all electrons within 0.15 L of a point).  Burn-in with the engine's Metropolis sampler,
then samples from psi^2.  A chain is trapped if its mean log|psi| is more than 8 robust sd above the uniform median or its
mean energy is more than 10 robust sd from the uniform median.  Also: log|psi| of the starts, nearest-neighbour distance
at the end, kinetic balance (flux = K (-lap - 2 g2)) and split R-hat."""
import json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
JC = os.environ.get("JC", os.path.join(HERE, "../repo/research/joint-cells"))
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, JC)
sys.path.insert(1, os.path.join(JC, "../fixed-node-26"))
import joint, law, fn, smooth  # noqa: E402

CHAINS = int(os.environ.get("CHAINS", 16))
BURN = int(os.environ.get("BURN", 1500))
DRAWS = int(os.environ.get("DRAWS", 16))
KINDS = ("uniform", "squeeze0.3", "squeeze0.5", "squeeze0.7", "clump", "droplet")


def starts(L, N, m, seed):
    r = np.random.default_rng(seed)
    out = {"uniform": r.random((m, N, 2)) * L}
    for s in (0.3, 0.5, 0.7):
        out[f"squeeze{s}"] = (0.5 + s * (r.random((m, N, 2)) - 0.5)) * L
    c = r.random((m, N, 2))
    q = r.random((m, N)) < 0.5
    c[q] = 0.5 + 0.3 * (c[q] - 0.5)
    out["clump"] = c * L
    ctr = r.random((m, 1, 2))
    d = r.normal(size=(m, N, 2))
    d /= np.linalg.norm(d, axis=-1, keepdims=True)
    d *= np.sqrt(r.random((m, N, 1))) * 0.15
    out["droplet"] = ((ctr + d) % 1.0) * L
    return out


def nn_dist(x, L):
    """mean nearest-neighbour distance, minimum image"""
    d = x[:, :, None, :] - x[:, None, :, :]
    d -= L * np.round(d / L)
    d = np.sqrt((d ** 2).sum(-1))
    d[:, np.arange(x.shape[1]), np.arange(x.shape[1])] = np.inf
    return d.min(-1).mean(-1)


def run(f, N, rs, seed=7):
    t0 = time.time()
    th, centre, _ = joint.state(f, (N, rs))
    th = np.array(th, float)
    L = fn.L
    K = 1e6 / rs ** 2  # kinetic prefactor in uHa/e units? set below from the engine instead
    S = starts(L, N, CHAINS, seed)
    thin = joint.thin(N, rs)
    step = 0.13 * (26 / N) ** 0.55 * (30 / rs) ** 0.25

    def argument(t, x, eps=1e-3):
        f_ = lambda e: smooth.engine({k: v * e if k in ("f0", "fg", "fv", "ft", "fs") else v for k, v in law.unflat(t).items()}, rs).val(x)[:, 0]
        return (f_(eps) - f_(0)) / eps

    if centre is not None:
        x = S["uniform"].copy()
        for k in range(3):
            x = smooth.engine(law.unflat(th), rs).vmc(x, seed * 31 + k, BURN // 3, 1, 1, step)[0][:, -1]
            th[law.START["f0"]] += centre - np.median(argument(th, x))
    s = smooth.engine(law.unflat(th), rs)
    res = {}
    for i, kind in enumerate(KINDS):
        x = S[kind].reshape(CHAINS, -1)
        lp0 = s.ev(x)[0][:, 0]
        acc = []
        for k in range(4):
            xs, o, a = s.vmc(x, seed * 100 + 10 * i + k, BURN // 4, 1, thin, step)
            x = xs[:, -1]
            acc.append(float(np.mean(a)))
        xs, o, a = s.vmc(x, seed * 100 + 10 * i + 9, thin * 5, DRAWS, thin, step)
        acc.append(float(np.mean(a)))
        res[kind] = dict(lp_start=lp0, E=o[..., 4].mean(1), lp=o[..., 0].mean(1), E_half=[o[:, : DRAWS // 2, 4], o[:, DRAWS // 2:, 4]],
                         flux=-(o[..., 2] + 2 * o[..., 3]).mean(1), nn=nn_dist(xs[:, -1].reshape(CHAINS, N, 2), L), acc=acc,
                         rhat=float(fn.rhat(o[..., 4])))
    u = res["uniform"]

    def rob(v):
        m = np.median(v)
        return m, 1.48 * np.median(np.abs(v - m)) + 1e-12
    ml, sl = rob(u["lp"])
    me, se = rob(u["E"])
    out = dict(cell=f"{N}@{rs:g}", state=f, kinds={})
    for kind in KINDS:
        r = res[kind]
        bad = (r["lp"] > ml + 8 * sl) | (np.abs(r["E"] - me) > 10 * se)
        clumped = r["nn"] < 0.6 * np.median(u["nn"])
        out["kinds"][kind] = dict(
            trapped=int(bad.sum()), still_clumped=int(clumped.sum()), n=len(bad),
            E=float(r["E"].mean()), E_se=float(r["E"].std(ddof=1) / np.sqrt(len(r["E"]))),
            lp=float(r["lp"].mean()), lp_max=float(r["lp"].max()),
            lp_start_median=float(np.median(r["lp_start"])), lp_start_max=float(np.max(r["lp_start"])),
            nn=float(r["nn"].mean()), flux_balance=float(r["flux"].mean()), rhat=r["rhat"], acc=r["acc"],
            per_chain_E=[round(float(v), 1) for v in r["E"]], per_chain_lp=[round(float(v), 2) for v in r["lp"]])
    out["uniform_lp_median"] = float(ml)
    out["seconds"] = time.time() - t0
    return out


if __name__ == "__main__":
    f, outp, label = sys.argv[1], sys.argv[2], sys.argv[3]
    N, rs = fn.N, float(os.environ["RS"])
    old = json.load(open(outp)) if os.path.exists(outp) else {}
    o = run(f, N, rs)
    old[label] = o
    json.dump(old, open(outp, "w"), indent=1)
    print(label, o["cell"], "uniform lp median %.1f" % o["uniform_lp_median"], "[%.0f s]" % o["seconds"], flush=True)
    for k, v in o["kinds"].items():
        print("   %-11s trapped %d/%d clumped %d  E %.1f +- %.1f  lp %.1f (max %.1f)  start lp median %.1f max %.1f  nn %.2f  kbal %.2f  rhat %.2f  acc %s" % (
            k, v["trapped"], v["n"], v["still_clumped"], v["E"], v["E_se"], v["lp"], v["lp_max"], v["lp_start_median"], v["lp_start_max"], v["nn"],
            v["flux_balance"], v["rhat"], " ".join("%.2f" % a for a in v["acc"])), flush=True)
