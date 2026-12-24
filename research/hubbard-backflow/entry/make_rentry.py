"""make_entry_tp.py for states with a two-body response: make_rentry.py state.npz instance.json out_dir. For wide/rbf_host_state.py"""
import json, os, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(here)); import cbf, rbf, hubbf as H
st, R, c, c0, z = rbf.load(sys.argv[1]); d = json.load(open(sys.argv[2])); out = sys.argv[3]; os.makedirs(out, exist_ok=True); g = st.geo; p = d["params"]
assert (d["lattice"], p["Nf"] * 2, p["U"], p.get("t2", 0), p.get("t1", 1), d["boundary"], g.rb) == (f"rectangular-{g.lx}x{g.ly}", st.N, st.U, st.t2, 1, "P", 4), (d["instance_id"], st.N, st.U, st.t2)
rbf.store(f"{out}/state.npz", R, c, c0); json.dump({q: d[q] for q in ("model", "lattice", "n_sites", "boundary", "params", "instance_id", "rows")}, open(f"{out}/instance.json", "w"), indent=1)
r = H.seeds(48, 3); x = H.random_conf(g.lat, 48, st.N // 2, st.N // 2, 3); st.run(x, r, burn=40, eloc=False); R.run(c, c0, x, r, burn=20, ns=0, eloc=False); _, e, l, _ = R.run(c, c0, x.copy(), r, ns=1, thin=0); rbf.grad(R, c, c0, x, cbf.classes(g, freeze=("O", "J")), np.zeros(R.P, np.int32), 1); sg = R.sg
np.savez(f"{out}/configs.npz", x=np.concatenate([x >> 1, x & 1], 1).astype(np.int8), logpsi=l[0] + 1j * np.pi * (sg < 0), eloc=e[0])
