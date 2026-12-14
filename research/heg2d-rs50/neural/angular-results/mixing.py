# SPDX-License-Identifier: Apache-2.0
"""Auxiliary mixing diagnostics for the two angular runs. Run in angular-results."""
import json
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "review"))
from audit_statistics import custom_rank_split_rhat as rhat

out = {}
for seed in (609183, 327048):
    with np.load(f"angle_{seed}.npz", allow_pickle=False) as data:
        e, local, w, ibp = data["values"].transpose(2, 0, 1)
    w = w/w.mean()
    row = dict(weight_rhat=rhat(w), overlap=1/(w*w).mean())
    for key, estimate in [("local", local), ("integration_by_parts", ibp)]:
        influence = w*(estimate-(w*estimate).mean())-(e-e.mean())
        row[key] = rhat(influence)
    out[seed] = row
print(json.dumps(out, indent=2, allow_nan=False))
