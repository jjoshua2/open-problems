"""Reduced budget integration test of the packaged state. This is not a pair."""
from pathlib import Path
import sys, json, hashlib
import jax
jax.config.update("jax_enable_x64", True)
from qrec_verify import continuum as C, external as EX, measure as Me
d = Path(sys.argv[1]).resolve()
inst=json.loads((d/"qmbl.json").read_text())
seed = int(sys.argv[1])*10000+250
module = d/"state.py"
if len(sys.argv)>2:
    module = Path("candidate.py").resolve()
    seed = 390255
state = EX.load_state("jax:"+str(module)+":build",str(d/"params.npz"),inst)
try:
    card = C.evaluate(inst,state.model,state.variables,seed=seed,chunk=4,min_samples=256,n_chains=16,
                      block=16,heg_residuals=True,state_id=hashlib.sha256((d/"params.npz").read_bytes()).hexdigest())
    card.update(seed=seed, evidence="diagnostic screen only", full_budget=False)
    Path(f"{seed}-screen.json").write_text(Me.to_json(card,indent=2)+"\n")
    print(card["status"], [g["name"] for g in card["physics_gates"] if not g["pass"]],card["heg_diagnostics"]["kinetic"]["alerts"])
finally:
    state.close()
