"""python measure.py host.npz dress.json samples_per_chain seed     direct energy of the full state: 32 fresh random starts and 32 stored ones, compared"""
import json, sys, time, numpy as np, pair, dress
c, x, name = dress.load(sys.argv[1]); r = json.load(open(sys.argv[2])); N = c.N; T, s = int(sys.argv[3]), int(sys.argv[4]); t0 = time.time(); tw = pair.factor(r["t"], r["m"], r["q"]); x = np.concatenate([np.concatenate([x] * 8)[:32], c.start(32, s)]); x, *_ = c.run(x, tw, 900 + s, 400, 1, 1, 0); x, o, a, _ = c.run(x, tw, 1900 + s, 0, T, 2); e = o[..., 3] / N
f = lambda y: "%.6f(%.6f)" % pair.mean_se(y); print(name, "E/N", f(e), "| stored starts", f(e[:32]), "random starts", f(e[32:]), "| halves", f(e[:, :T // 2]), f(e[:, T // 2:]), f"| var/N {o[...,3].var()/N:.4f} acc {a.mean():.3f} {time.time()-t0:.0f} s")
r.update(direct=pair.mean_se(e)[0], direct_se=pair.mean_se(e)[1]); json.dump(r, open(sys.argv[2], "w"), indent=1)
