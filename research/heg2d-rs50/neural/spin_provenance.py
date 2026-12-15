# SPDX-License-Identifier: Apache-2.0
"""Archive the pilot and independent checksums after spin_map.py generation."""
import json
import numpy as np
from spin_flow import FIT, NEW, HERE, OUT, digest, slopes, BASES

info = dict(samples={},pilot={},step=.0035,grid=[.001,.002,.004])
for b in FIT:
    assert set(FIT[b]).isdisjoint(NEW[b])
    grid = np.stack([np.load(HERE/f"pilot_{s}.npy") for s in FIT[b]])
    info["pilot"][b] = dict(train=FIT[b],test=NEW[b],base_sha256=BASES[b],
                            spin_sha256=digest(OUT/f"low_spin_{b}.npz"),
                            slopes=slopes(b).tolist(),pilot=grid.tolist())
    for s in NEW[b]:
        path = OUT/f"samples_{s}.npz"
        with np.load(path) as f:
            rates = f["rates"].mean(0).tolist()
            np.testing.assert_array_equal(f["energy"],np.load(HERE/f"test_{s}.npz")["base"])
        info["samples"][s] = dict(base=b,rates=rates,sha256=digest(path),
                                  series_sha256=digest(HERE/f"test_{s}.npz"))
(HERE/"provenance.json").write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")
