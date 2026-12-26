"""Re-evaluate stored MPS with a tight MPO without changing the state."""

import math
import sys

from train import b, base, build, d, from_tag, n


def contract(tag, mpo):
    ket = from_tag(tag, dot=1)
    norm = d.expectation(ket, d.get_identity_mpo(), ket)
    if not math.isfinite(norm) or abs(norm - 1) > 2e-8:
        raise ValueError(norm)
    e = d.expectation(ket, mpo, ket) / norm
    if not math.isfinite(e):
        raise ValueError(e)
    print("STORED", tag, norm, e, e / n, flush=True)
    return e


def load():
    if not (base / "tight.mpo").exists():
        mpo = build(1e-17)
        mpo.save_data(str(base / "tight.tmp"))
        (base / "tight.tmp").rename(base / "tight.mpo")
    else:
        mpo = b.su2.MPO(n)
        mpo.load_data(str(base / "tight.mpo"))
        print("LOADED", mpo.n_sites, mpo.const_e, flush=True)
        assert mpo.n_sites == 102
    return mpo


if __name__ == "__main__":
    mpo = load()
    for start in sys.argv[1:]:
        contract(start, mpo)
