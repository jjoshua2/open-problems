# SPDX-License-Identifier: Apache-2.0
"""Materialize both frozen response directions for the two starting checkpoints."""
import json
import numpy as np
from fit_modes import digest, OUT
from spin_response import ROOT, freq, N
from response_test import motion

if __name__=="__main__":
    fit = json.loads((ROOT/"fit.json").read_text())
    rng = np.random.default_rng(781043)
    y = rng.random((10,N,2))
    report = {}
    for b in fit["test"]:
        src = OUT/f"low_spin_{b}.npz"
        assert digest(src) == json.loads((OUT/f"lowfit_{b}.json").read_text())["models"]["spin"]["sha256"]
        for arm in ("simple","joint"):
            state = dict(np.load(src))
            p = state["p"]
            before = p.copy()
            d = np.asarray(fit["models"][arm]["params"])
            p[8:16] += d[:8]/N
            np.testing.assert_allclose((p-before)[8:16]*N,d[:8],rtol=0,atol=1e-13)
            state["flow"] = t = d[8:]
            assert abs(t)@freq<.25
            x = y+motion(y,t)
            z = x.copy()
            for _ in range(24):
                z = x-motion(z,t)
            np.testing.assert_allclose(z,y,rtol=0,atol=1e-14)
            dest = ROOT/f"{arm}_{b}.npz"
            np.savez(dest,**state)
            report[dest.name] = dict(sha256=digest(dest),source_sha256=digest(src),bound=float(abs(t)@freq))
    (ROOT/"checkpoints.json").write_text(json.dumps(report,indent=2)+"\n")
