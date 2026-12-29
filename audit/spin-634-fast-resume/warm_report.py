"""Summarize a guided checkpoint from the original pair directory, without publishing raw chains.

Use read_progress.py and the index kept next to run.sh on the scoring machine.
Example from that directory: python /path/to/warm_report.py first
"""
import hashlib
import io
import json
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path.cwd()))
from read_progress import report


def counts(a):
    return dict(count=len(a), zero=int((a == 0).sum()), total=int(a.sum()),
                minimum=int(a.min()), median=float(np.median(a)), maximum=int(a.max()))


def snapshot(label):
    summary = report(label)
    raw = Path(f"results/{label}.json.progress.npz").read_bytes()
    d = json.loads(Path(f"results/{label}.diagnostics.json").read_bytes())
    assert summary["sha256"] == hashlib.sha256(raw).hexdigest(), "save changed, repeat"
    g = summary["guided_burn"]
    assert g == d["guided_burn"] and not g["ordinary_extra"] and not summary["blocks"]
    assert summary["seed"] == d["seed"] and summary["burn"] == d["burn"][-1]["sweeps"]
    with np.load(io.BytesIO(raw), allow_pickle=False) as z:
        moves = counts(z["a.burn_moves"])
        changes = counts(z["a.burn_changes"])
    assert moves["count"] == d["chains"] * g["replicas"]
    assert changes["count"] == d["chains"] and changes["total"] == g["physical_changed"]
    assert moves["minimum"] == g["min_moves"] and changes["minimum"] == g["min_physical_changes"]
    assert moves["total"] <= g["direct_accepted"] + g["outer_accepted"]
    a, b = d["burn"][-2:]
    rate = b["seconds"] / (b["sweeps"] - a["sweeps"])
    elapsed_rate = (b["elapsed_s"] - a["elapsed_s"]) / (b["sweeps"] - a["sweeps"])
    end = b["elapsed_s"] + rate * (d["n_burn"] - 16 - b["sweeps"])
    return dict(checkpoint=summary, per_replica_moves=moves, per_ladder_guide_changes_at_beta_one=changes,
                intervals=d["burn"], last_interval_s_per_sweep=rate,
                elapsed_delta_s_per_sweep=elapsed_rate, projected_guide_hours_at_last_rate=end/3600,
                hours_left_for_ordinary_and_production_at_last_rate=(d["max_seconds"] - end)/3600)


if __name__ == "__main__":
    print(json.dumps(snapshot(sys.argv[1]),indent=2,allow_nan=False))
