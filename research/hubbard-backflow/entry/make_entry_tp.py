"""make_entry.py for cells with t' (not in targets/v1.json): make_entry_tp.py state.npz instance.json out_dir. The instance file is QMBL's own (data/Hubbard in its data repository).
state.npz also keeps geo, U and t2, so that both log psi codes can read it (state.py and wide/cbf_host_state.py)."""
import json, os, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(here)); import cbf, hubbf as H
st, _ = cbf.load(sys.argv[1]); d = json.load(open(sys.argv[2])); out = sys.argv[3]; os.makedirs(out, exist_ok=True); g = st.geo; p = d["params"]
assert (d["lattice"], p["Nf"] * 2, p["U"], p["t2"], p["t1"], d["boundary"], g.rb) == (f"rectangular-{g.lx}x{g.ly}", st.N, st.U, st.t2, 1, "P", 4), (d["instance_id"], st.N, st.U, st.t2)
st.save(f"{out}/state.npz"); json.dump({k: d[k] for k in ("model", "lattice", "n_sites", "boundary", "params", "instance_id", "rows")}, open(f"{out}/instance.json", "w"), indent=1)
x = H.random_conf(g.lat, 48, st.N // 2, st.N // 2, 3); st.run(x, H.seeds(48, 3), burn=40, eloc=False); e, l, sg, _, _ = st.evaluate(x); np.savez(f"{out}/configs.npz", x=np.concatenate([x >> 1, x & 1], 1).astype(np.int8), logpsi=l + 1j * np.pi * (sg < 0), eloc=e)
