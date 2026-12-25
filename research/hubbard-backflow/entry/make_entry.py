"""Files for the verifier from a cbf state: make_entry.py state.npz instance_id out_dir [qmbl.json]. qmbl.json: the row file of a cell that is not in targets/v1.json. Writes state.npz (only what log psi needs), instance.json and
configs.npz with 48 sampled configurations and the C++ engine's log psi for them."""
import json, os, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(here)); import cbf, hubbf as H
st, _ = cbf.load(sys.argv[1]); iid, out = sys.argv[2:4]; os.makedirs(out, exist_ok=True); g = st.geo; assert g.rb == 4 and iid.split("/")[1] == f"rectangular-{g.lx}x{g.ly}_{g.L}_P_{st.N // 2}_{st.U:g}" + (f"_t12_{st.t2:g}" if st.t2 else ""), iid
np.savez(f"{out}/state.npz", **{k: getattr(st, k) for k in cbf.KEYS}); 
if len(sys.argv) > 4: i = json.load(open(sys.argv[4])); row = min((r for r in i["rows"] if r["bound_type"] == "variational"), key=lambda r: r["energy"]); row = {k: row.get(k) for k in ("energy", "sigma", "bound_type", "method", "reference")}
else: i = [x for x in json.load(open(os.path.join(here, "../../../targets/v1.json")))["instances"] if x["instance_id"] == iid][0]; row = i["target_at_freeze"]
json.dump(dict({k: i[k] for k in ("model", "lattice", "n_sites", "boundary", "params", "instance_id")}, rows=[row]), open(f"{out}/instance.json", "w"), indent=1)
x = H.random_conf(g.lat, 48, st.N // 2, st.N // 2, 3); st.run(x, H.seeds(48, 3), burn=40, eloc=False); e, l, sg, _, _ = st.evaluate(x); np.savez(f"{out}/configs.npz", x=np.concatenate([x >> 1, x & 1], 1).astype(np.int8), logpsi=l + 1j * np.pi * (sg < 0), eloc=e)
