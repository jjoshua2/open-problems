import sys, numpy as np, fit, time
t0 = time.time(); zs = [np.load(f"{fit.B}/prod{a}.npz") for a in "AB"]; x, e, F, G = (np.concatenate([z[k].reshape(96, 80, *z[k].shape[1 if k in "FG" else 2:]) if k in "FG" else z[k] for z in zs], 1) for k in "xeFG"); F = F.reshape(-1, F.shape[-1]); G = G.reshape(-1, *G.shape[2:])
import products as p
S = fit.Set(x, e, [(F, G, p.nm)]); nm = S.names; two = np.array(["." in n.replace("g.6", "g06") for n in nm]); parts = [n.replace("g.6", "g06").replace("g1.7", "g17").split(".") for n in nm]
has = lambda *a: np.array([any(q in a for q in w) for w in parts]); sub = lambda *a: np.array([all(q in a for q in w) for w in parts])
g = ["g06s", "g06a", "g1s", "g1a", "g17s", "g17a"]; ch = ["c1", "c2", "c4"]; sp = ["s1", "s2", "s4", "s5"]
P = ~two
def go(lab, i, r=1e-3): o = S.linear(i, r); print(f"{lab:36s} n {i.sum():3d} first-order dE {o[0]:7.2f} +- {o[1]:.2f} [{time.time()-t0:.0f}s]", flush=True); return o
if __name__ == "__main__":
    go("collective coordinates only", P); go("+ Gaussian forces", P | sub(*g)); go("+ Gaussians, charge shells", P | sub(*g, *ch)); go("+ Gaussians, all shells", P | sub(*g, *ch, *sp)); go("+ U, S only", P | sub("U", "S")); go("+ U, S, V", P | sub("U", "S", "V"))
    go("+ anything with S or U", P | (two & has("S", "U"))); go("+ S with anything", P | (two & has("S"))); go("+ U with anything", P | (two & has("U"))); go("+ S or U, no spin shells", P | (two & has("S", "U") & ~has(*sp))); go("everything but spin shells", P | (two & ~has(*sp)))
    for r in (3e-4, 3e-3): go(f"everything, ridge {r:g}", P | True, r)
    go("everything", P | True)
    go("no V", P | (two & ~has("V"))); go("no spin shells, no V", P | (two & ~has("V", *sp))); go("spin shells with U S V", P | (two & (sub("U", "S", "V") | (has("U", "S", "V") & has(*sp)))))
    e0 = S.e - S.e.mean(); print("one clock on E_L, same samples: see oneclock.py (about -21)")
