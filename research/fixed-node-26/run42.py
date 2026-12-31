"""42 electrons: python run42.py predict|direct field points seed"""
import json, os, sys, time, numpy as np, fn, dress, base42
B = os.environ.get("BANKS", "/home/user/banks"); mode, field, points, seed = sys.argv[1], *map(int, sys.argv[2:5]); s = base42.state(field); t = time.time(); name = f"{B}/dress42_{field}_{points}"
if mode == "predict":
    z = np.load(f"{B}/b42_{field}.npz")["x"][:, -1]; xs, o, a = s.vmc(z, 100 + seed, 2500, 96, 20, .10); tw, r = dress.predict(s, xs, o, points, 1e-3); json.dump(dict(tw=[float(q) for q in tw], forecast=r), open(name + ".json", "w")); np.savez(name + "_x.npz", x=xs)
else:
    tw = json.load(open(name + ".json"))["tw"]; z = np.load(name + "_x.npz")["x"][:, seed % 96] if seed % 2 else fn.start(64, seed); xs, o, r = dress.direct(s, tw, z, 900 + seed, 800 if seed % 2 else 3000, 60, 20, .10); np.savez(f"{name}_direct{seed}.npz", x=xs, o=o)
print(mode, field, points, json.dumps(r), "time %.0f" % (time.time() - t), flush=True)
