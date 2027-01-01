"""recheck.py DIR PARAMS INSTANCE [SAMPLES]: the repaired compression check on a state that passed a full pair.
Both samplers draw new samples with the repaired code, then the check runs with 40 seeds on each."""
import os, sys, json, time
d, params, key = sys.argv[1:4]; n = int((sys.argv + [16384])[4])
os.environ["QMBL_ISOLATE"] = "0"
sys.path[:0] = [os.environ["VERIFIER"], d]; os.chdir(d)
import jax; jax.config.update("jax_enable_x64", True)
from qrec_verify import external as EX, instance as I, continuum as CT, atoms as A, solids as S
inst = I.load(key); st = EX.load_state("jax:state.py:build", params, inst)
for second in (False, True):
    got, real = [], CT.compression_gate
    def keep(*a, **kw): got.append((a, kw)); return real(*a, **kw)
    CT.compression_gate = keep
    t = time.time()
    card = (S if inst["model"] == "Solid" else A).evaluate(inst, st.model, st.variables, seed=101 + second, second=second, min_samples=n, log=lambda *a: None)
    CT.compression_gate = real
    (a, kw), = got
    out = [real(*a, **dict(kw, seed=s)) for s in range(40)]
    print(key, "second" if second else "first", f"E {card['energy_total']:.5f} +- {card['sigma_total']:.5f}", "passes", sum(g["pass"] for g in out), "of 40, largest B",
          round(max(g["value"] for g in out), 2), "spins", kw.get("n_up"), "nuclei", len(kw["anchors"]), f"{time.time() - t:.0f} s", flush=True)
