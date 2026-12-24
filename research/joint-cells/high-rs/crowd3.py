"""Crowded-start / droplet check for a 3D joint state (research/joint-cells, dress-3d engine).

python crowd3.py shared.npz out.json N@rs [N@rs ...]

Starts W chains per cell: ordinary uniform starts, starts squeezed towards the centre (0.3, 0.5, 0.7 of the cell),
half the electrons in a clump, and one tight droplet (all electrons within 0.15 L of a point).  Every chain is
burned in with the Metropolis sampler of fn3, then sampled.  A chain counts as trapped if its mean log|psi| is
more than 8 robust sd above the median of the ordinary chains, or its mean energy is more than 10 robust sd
from the ordinary median.  Also reports the log|psi| of the start configurations themselves and the kinetic balance."""
import json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
JC = os.environ.get("JC", os.path.join(HERE, "../repo/research/joint-cells"))
sys.path.insert(0, JC)
sys.path.insert(0, os.environ.get("DRESS3D", os.path.join(JC, "../dress-3d")))
os.environ.setdefault("DIM", "3")
import fn3, law3 as law

CHAINS = int(os.environ.get("CHAINS", 16))  # per kind
BURN = int(os.environ.get("BURN", 1500))
DRAWS = int(os.environ.get("DRAWS", 16))
KINDS = ("uniform", "squeeze0.3", "squeeze0.5", "squeeze0.7", "clump", "droplet")


def starts(L, N, m, seed):
    r = np.random.default_rng(seed)
    out = {}
    out["uniform"] = r.random((m, N, 3)) * L
    for s in (0.3, 0.5, 0.7):
        out[f"squeeze{s}"] = (0.5 + s * (r.random((m, N, 3)) - 0.5)) * L
    c = r.random((m, N, 3))
    q = r.random((m, N)) < 0.5
    c[q] = 0.5 + 0.3 * (c[q] - 0.5)
    out["clump"] = c * L
    ctr = r.random((m, 1, 3))
    d = r.normal(size=(m, N, 3))
    d /= np.linalg.norm(d, axis=-1, keepdims=True)
    d *= (r.random((m, N, 1)) ** (1 / 3)) * 0.15
    out["droplet"] = ((ctr + d) % 1.0) * L
    return out


def theta_of(f, N, rs):
    if ":" in f:
        f, c = f.split(":")
        z = np.load(f)
        th = law.flat({k: z[k] for k in law.ORDER if k in z.files})
        src = tuple(float(v) for v in c.split("@"))
        if src == (N, rs):
            return th
        return law.cell(law.lift(th, int(src[0]), src[1], "rpa1"), N, rs, "rpa1"), None
    z = np.load(f)
    if "theta" in z.files:
        return z["theta"]
    return law.cell(z["Q"], N, rs, str(z["basis"])), float(z["centre"])


def run(f, N, rs, seed=7):
    t0 = time.time()
    g = fn3.Gas(N, rs)
    th = theta_of(f, N, rs)
    centre = None
    if isinstance(th, tuple):
        th, centre = th
    th = np.array(th, float)
    L = g.C.L
    S = starts(L, N, CHAINS, seed)
    thin = int(round(8 * (N / 14) ** 0.4))
    tau = 0.03 * (14 / N) ** 0.6 * (9 / rs) ** 0.5

    def argument(t, x, eps=1e-3):
        def ff(e):
            t2 = t.copy()
            for k in ("fg", "fv", "ft", "fs", "f0"):
                t2[law.START[k] : law.START[k] + law.SIZE[k]] *= e
            return g.ev(law.unflat(t2), x)["val"]
        return (ff(eps) - ff(0)) / eps

    if centre is not None:  # same centering rule as cellworker3
        x = S["uniform"].copy()
        for k in range(3):
            x = g.sample(law.unflat(th), x, seed * 31 + k, 0, 1, BURN // 3, tau)[0][:, -1]
            th[law.START["f0"]] += centre - np.median(argument(th, x))
    P = law.unflat(th)
    res = {}
    for i, kind in enumerate(KINDS):
        x = S[kind]
        o0 = g.ev(P, x)
        lp0 = o0["val"]
        acc = []
        for k in range(4):  # burn in stages, step size adapted
            xs, a = g.sample(P, x, seed * 100 + 10 * i + k, BURN // 4, 1, thin, tau)
            x = xs[:, -1]
            acc.append(float(a[0]))
            tau *= np.clip(a[0] / 0.6, 0.7, 1.4)
        xs, a = g.sample(P, x, seed * 100 + 10 * i + 9, thin * 5, DRAWS, thin, tau)
        o = g.ev(P, xs)
        res[kind] = dict(lp_start=lp0, E=o["E"].mean(1), lp=o["val"].mean(1), g2=o["g2"].mean(1), lap=o["lap"].mean(1),
                         Eall=o["E"], acc=acc + [float(a[0])], x=xs[:, -1])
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
        # chains whose electrons are still clumped: mean nearest-neighbour distance vs uniform
        out["kinds"][kind] = dict(
            trapped=int(bad.sum()), n=len(bad),
            E=float(r["E"].mean()), E_se=float(r["E"].std(ddof=1) / np.sqrt(len(r["E"]))),
            E_good=float(r["E"][~bad].mean()) if (~bad).any() else None,
            lp=float(r["lp"].mean()), lp_max=float(r["lp"].max()),
            lp_start_median=float(np.median(r["lp_start"])), lp_start_max=float(np.max(r["lp_start"])),
            acc=r["acc"],
            flux=float(g.K * (-r["lap"] - 2 * r["g2"]).mean()),
            per_chain_E=[round(float(v), 1) for v in r["E"]], per_chain_lp=[round(float(v), 2) for v in r["lp"]])
    out["uniform_lp_median"] = float(ml)
    out["seconds"] = time.time() - t0
    return out


if __name__ == "__main__":
    f, outp = sys.argv[1], sys.argv[2]
    old = json.load(open(outp)) if os.path.exists(outp) else {}
    for c in sys.argv[3:]:
        N, rs = int(c.split("@")[0]), float(c.split("@")[1])
        o = run(f, N, rs)
        old[o["cell"]] = o
        json.dump(old, open(outp, "w"), indent=1)
        print(o["cell"], "uniform lp median %.1f" % o["uniform_lp_median"], "[%.0f s]" % o["seconds"], flush=True)
        for k, v in o["kinds"].items():
            print("   %-11s trapped %d/%d  E %.1f +- %.1f  lp %.1f (max %.1f)  start lp median %.1f max %.1f  flux %.0f  acc %s" % (
                k, v["trapped"], v["n"], v["E"], v["E_se"], v["lp"], v["lp_max"], v["lp_start_median"], v["lp_start_max"], v["flux"],
                " ".join("%.2f" % a for a in v["acc"])), flush=True)
