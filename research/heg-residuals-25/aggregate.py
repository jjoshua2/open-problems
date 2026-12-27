"""Summarize equal-draw averages and the dispersion between independent ensembles."""
import json
from pathlib import Path
import numpy as np
from scipy.stats import chi2

def pool(seeds):
    rows = [json.loads(Path(f"{j}-closure.json").read_text()) for j in seeds]
    count = np.array([r['chains']*r['draws'] for r in rows])
    w = count/count.sum()
    result = dict(seeds=seeds, configurations=int(count.sum()))
    for key in ["dirichlet", "direct"]+(["vs_six"] if "vs_six" in rows[0] else []):
        v = np.array([r[key]["delta"] for r in rows])
        se = np.array([r[key]["se"] for r in rows])
        q = np.sum(((v-np.average(v, weights=se**-2))/se)**2)
        result[key] = dict(delta=float(v@w), within_se=float(np.linalg.norm(w*se)),
                           q=float(q), heterogeneity_p=float(chi2.sf(q,len(v)-1)))
    return result

summary = {label:pool(seeds) for label,seeds in
           [("square", [390253,390254]), ("cube_initial",[510251,510255]),
            ("cube_followup",[510256,510257]), ("cube_pooled",[510251,510255,510256,510257])]}
Path("aggregate.json").write_text(json.dumps(summary,indent=2)+"\n")
for label, s in summary.items():
    print(label,s["dirichlet"],s["direct"])
