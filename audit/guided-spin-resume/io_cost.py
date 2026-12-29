"""Synthetic I/O cost only. Run from the verifier checkout with PYTHONPATH=.
No submitted wave function, sampler or scoring. Output is a JSON diagnostic.
"""
import json
from pathlib import Path
import tempfile
from time import perf_counter
from types import SimpleNamespace

import numpy as np

from qrec_verify.resume import Checkpoint


def bench(root, nc, replicas):
    # Uncompressed CPU arrays of the late production shapes. Include a full
    # budget to bound the sample series and one 256 KiB stand-in report.
    n = 196
    width = 16
    count = 65536 // nc // width
    state = dict(spins=np.ones((nc * replicas, n), np.int8), logp=np.zeros(nc * replicas),
                 beta=np.ones((nc, replicas)), rng=np.ones(2, np.uint32),
                 moves=np.zeros(nc * replicas, np.int64))
    vs = SimpleNamespace(sampler_state=state)
    ck = Checkpoint(root / f"case-{nc}", {"synthetic": True})
    arrays = dict(e_b=[np.zeros((nc, width), complex)] * count, l_b=[np.zeros((nc, width))] * count,
                  a_b=[np.zeros(nc)] * count, last=np.ones((nc, n), np.int8),
                  witnesses=np.ones((count * 2, n), np.int8))
    if replicas == 1:
        arrays["z_b"] = [np.zeros((nc, width), complex)] * count
    else:
        arrays["physical"] = [np.ones((nc, n), np.int8), np.zeros(nc)]
    writes, reads = [], []
    for _ in range(11):
        t = perf_counter()
        ck.save(vs, {"mock_report": "x" * (256 * 1024)}, arrays, {})
        w = perf_counter()
        assert ck.failed is None
        head, data = ck._read()
        r = perf_counter()
        assert head["lists"]["e_b"] == count and len(data["a.witnesses"]) == count * 2
        writes.append((w - t) * 1000)
        reads.append((r - w) * 1000)
    return dict(chains=nc, replicas=replicas, bytes=ck.path.stat().st_size,
                write_ms=writes, read_ms=reads, median_warm_write_ms=float(np.median(writes[1:])),
                median_warm_read_ms=float(np.median(reads[1:])))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=".") as d:
        print(json.dumps([bench(Path(d), 256, 16), bench(Path(d), 1024, 1)], indent=2))
