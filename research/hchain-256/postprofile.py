"""Measure actual storage after polishing, independently of retained metadata."""

import json
import os
import sys
import tempfile
from pathlib import Path

from overlap import inner, load
from spin_check import check, load_sz

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    tag = sys.argv[1]
    if tag not in ["PF90", "PA97"]:
        raise ValueError(tag)
    path = Path(os.environ["MPSDIR"])
    ref = load(path, "P200")
    state = load(path, tag)
    z = inner(state, state)
    fidelity = inner(state, ref) ** 2 / (z * inner(ref, ref))
    ranks = []
    for table in state[1:]:
        dims = {(n, s): v.shape[0] for (n, s, p, q), v in table.items() if s in (0, 1)}
        ranks.append(sum(dims.values()))
    size = sum((path / f"F.MPS.{tag}.{i}").stat().st_size for i in range(102))
    coeff = sum(v.size for table in state for v in table.values())
    with tempfile.TemporaryDirectory() as temp:
        _, ket = load_sz(path, tag, Path(temp))
        stats = check(ket)
    if abs(z - stats["norm_squared"]) > 1e-10:
        raise ValueError(z)
    print(
        json.dumps(
            dict(
                tag=tag,
                fidelity=fidelity,
                sum_squares=sum(v * v for v in ranks),
                peak=max(ranks),
                tensor_bytes=size,
                sz_coefficients=coeff,
                **stats,
            ),
            indent=2,
        )
    )
