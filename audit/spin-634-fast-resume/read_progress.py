"""Check one snapshot without locking the live score. Keep chain data private.
Run next to run.sh, with the same environment and matching index checkout.
"""
from pathlib import Path
import hashlib
import io
import json
import sys
from tempfile import TemporaryDirectory
import numpy as np

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root / "index/verifier"))
from qrec_verify import resume

def report(label):
    results = root / "results"
    plan = json.loads((results / "plan.json").read_text())
    assert plan["continues"] and plan["spin_trace"] and plan["spin_diagnostics"]
    rev = (root / "index/verifier/REVISION").read_text().strip()
    assert rev == plan["provenance"]["verifier_commit"] == (root / "verifier_commit").read_text().strip()
    raw = resume.beside(results / (label + ".json")).read_bytes()
    with np.load(io.BytesIO(raw), allow_pickle=False) as z:
        ident = json.loads(z["head"].item())["identity"]
    assert all(ident[k] == v for k,v in plan["provenance"].items())
    second = label == "second"
    assert ident["second"] == second and ident["seed"] == plan["seeds"][int(second)]
    assert ident["max_hours"] == plan["max_hours"] and ident["trace"]
    assert ident["chunk_size"] == 4096 and ident["host_chunk"] == 8192
    assert Path(ident["report_path"]) == results / (label + ".diagnostics.json")
    assert all(ident["runtime"][k] == v for k,v in plan["runtime"].items())
    with TemporaryDirectory() as temp:
        ck = resume.Checkpoint(Path(temp) / (label + ".json"),ident)
        ck.path.write_bytes(raw)
        head,data = ck._read()
    state = head["scalars"]
    guide = state["guide"]
    trace = state["watch"]
    assert trace["trace"] and guide["rng"] and guide["probes"]
    assert "a.burn_moves" in data and "a.burn_changes" in data
    assert all("s."+str(i) in data for i in range(head["leaves"]))
    assert guide["report"]["sweeps"] + guide["report"]["ordinary_extra"] == state["done"]
    return dict(label=label, verifier=rev, seed=ident["seed"], bytes=len(raw),
                sha256=hashlib.sha256(raw).hexdigest(), format=head["format"], checksum_ok=True,
                matches_plan=True, trace_enabled=True, sampler_leaves=head["leaves"],
                burn=state["done"], blocks=state["b"], resumed_at=head["resumed_at"],
                wall_s=state["wall"], engine=guide["engine"], guided_burn=guide["report"])
if __name__=="__main__":
    print(json.dumps(report(sys.argv[1] if len(sys.argv)>1 else "first"),indent=2,allow_nan=False))
