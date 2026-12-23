"""Files for the verifier from a cbf state: make_entry.py state.npz instance_id out_dir. Writes state.npz (only what log psi needs), instance.json and
configs.npz with 48 sampled configurations and the C++ engine's log psi for them."""
import json, os, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(here)); import cbf, hubbf as H
st, _ = cbf.load(sys.argv[1]); iid, out = sys.argv[2:4]; os.makedirs(out, exist_ok=True); g = st.geo; assert g.rb == 4 and iid.split("/")[1] == f"rectangular-{g.lx}x{g.ly}_{g.L}_P_{st.N // 2}_{st.U:g}", iid
np.savez(f"{out}/state.npz", **{k: getattr(st, k) for k in cbf.KEYS}); T = json.load(open(os.path.join(here, "../../../targets/v1.json"))); i = [x for x in T["instances"] if x["instance_id"] == iid][0]
row = dict(i["target_at_freeze"], energy=i["target_at_freeze"]["energy"]); json.dump(dict({k: i[k] for k in ("model", "lattice", "n_sites", "boundary", "params", "instance_id")}, rows=[row]), open(f"{out}/instance.json", "w"), indent=1)
x = H.random_conf(g.lat, 48, st.N // 2, st.N // 2, 3); st.run(x, H.seeds(48, 3), burn=40, eloc=False); e, l, sg, _, _ = st.evaluate(x); np.savez(f"{out}/configs.npz", x=np.concatenate([x >> 1, x & 1], 1).astype(np.int8), logpsi=l + 1j * np.pi * (sg < 0), eloc=e)
