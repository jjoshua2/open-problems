"""Refit the pair function underneath the factor, together with t, q and m, by stochastic reconfiguration on the full state.
python refit.py host.npz dress.json supercell steps samples out"""
import json, os, sys, time, numpy as np, pair, opt, dress
def full_derivs(c, cls, K, tw, X): O = np.empty((len(X), K + 3)); pair._l.derivs_full(c.N, len(c.bi), c.bi, c.bj, c.J, c.f, tw, K, np.ascontiguousarray(cls.ravel()), np.ones(c.N**2), len(X), np.ascontiguousarray(X), O); return O
def refit(c, cls, v, tw, x, steps, S, rate=.05, eps=1e-3, seed=5, maxt=1e9, log=10, fixed=()):
    N = c.N; K = len(v); T = max(1, S // len(x)); t0 = time.time(); H = []; av = []; tw = np.array(tw, float)
    for it in range(steps):
        c.f = np.ascontiguousarray(v[cls]); x, o, a, xs = c.run(x, tw, 7000 * seed + it, 50 if it == 0 else 4, T, 2, 1); e = o[..., 3].ravel(); X = xs.reshape(-1, N); O = full_derivs(c, cls, K, tw, X); med = np.median(e); ok = np.isfinite(e) & (np.abs(e - med) < 300 * np.median(np.abs(e - med))) & np.isfinite(O).all(1)
        dv = opt.sr(O[ok], e[ok], rate, eps); s = np.abs(v).max(); v = v + np.clip(dv[:K], -.05 * s, .05 * s); tw = np.array([tw[0] + np.clip(dv[K], -.01, .01), tw[1] + np.clip(dv[K + 2], -.1, .1), tw[2] * np.exp(np.clip(dv[K + 1], -.03, .03)), tw[3]]); v = v / np.abs(v).max(); H.append(e[ok].mean() / N)
        if it >= steps * .6: av.append(np.concatenate([v, tw]))
        if it % log == log - 1: print(f"  step {it+1}: E/N {np.mean(H[-log:]):.5f}  var/N {e[ok].var()/N:.4f}  t {tw[0]:.3f} q/N {tw[2]/N:.3f} m/N {tw[1]/N:.4f} kept {ok.mean():.4f} acc {a.mean():.3f}  {time.time()-t0:.0f} s", flush=True)
        if time.time() - t0 > maxt: break
    z = np.mean(av, 0) if av else np.concatenate([v, tw]); return z[:K], z[K:], x, H
if __name__ == "__main__":
    c, x, name = dress.load(sys.argv[1]); r = json.load(open(sys.argv[2])); k, e = str(np.load(sys.argv[1])["kind"]), tuple(int(q) for q in np.load(sys.argv[1])["ext"]); sup = tuple(map(int, sys.argv[3].split("x"))); N, b, cells, nb = opt.cluster(k, e); cls = opt.classes(cells, e, nb, sup); K = cls.max() + 1; v = np.array([c.f.ravel()[cls.ravel() == j].mean() for j in range(K)]); s = np.abs(v).max(); v /= s
    print(name, K, "parameters", flush=True); v, tw, x, H = refit(c, cls, v, pair.factor(r["t"], r["m"], r["q"]), x, int(sys.argv[4]), int(sys.argv[5]), maxt=float(os.environ.get("MAXT", 1e9))); np.savez(sys.argv[6] + ".npz", f=v[cls], x=x, hist=H, kind=k, ext=e, sup=sup); json.dump(dict(name=name, t=tw[0], m=tw[1], q=tw[2], refit_from=sys.argv[1]), open(sys.argv[6] + ".json", "w"), indent=1)
