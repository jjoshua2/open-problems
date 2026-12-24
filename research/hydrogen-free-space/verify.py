"""Local check with the official verifier's own code: same sampler, local energy and gates as `op_verify.py score`,
with the number of chains set by hand so that a 30-atom state fits a 4-core CPU.
usage: verify.py INSTANCE PARAMS.npz OUT.json [chains] [samples] [seed]"""
import os, sys, pathlib
os.environ.setdefault("QMBL_CHILD_SANDBOX", "0")
V = os.environ.get("QMBL_VERIFIER", "/home/user/qv"); sys.path.insert(0, V)
import op_verify as OV
import jax; jax.config.update("jax_enable_x64", True)
from qrec_verify import external as EX, molecule as MOL, score as SC
import inspect
if __name__ == "__main__":
    iid, params, out = sys.argv[1:4]; ch, ns, seed = [int(v) for v in (sys.argv[4:]+["512", "16384", "1"][len(sys.argv)-4:])]
    inst = OV.load_instance(f"{V}/instances/{iid}.json")
    spec = "jax:"+str(pathlib.Path(__file__).resolve().parent/"state.py")+":build"
    st = EX.load_state(spec, params, inst) if hasattr(EX, "load_state") else None
    from qrec_verify import progress; progress.start(out+".progress")
    card = MOL.evaluate(inst, st.model, st.variables, seed=seed, min_samples=ns, n_chains=ch, state_id=params, chunk=int(os.environ.get("CHUNK", "16")))
    card["seed"] = seed; card["verifier"] = OV.VERSION; card["isolation"] = st.info; st.close()
    pathlib.Path(out).write_text(SC.to_json(card))
    print(f"{iid} E/atom {card['energy_per_site']:.7f} +- {card['sigma_per_site']:.2g} status {card['status']} qualified {card['qualified']}")
    for g in card.get("gates", []): print("  gate", g.get("name"), g.get("status"), str(g.get("detail", g.get("value", "")))[:150])
    for g in card["physics_gates"]: print("  physics", g["name"], g["pass"], str(g.get("detail", ""))[:170])
