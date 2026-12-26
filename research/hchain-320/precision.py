"""Repeat a comparison holding states fixed and tightening both cutoffs."""

import sys
from pathlib import Path

import numpy as np
from tight import contract
from train import MPOAlgorithmTypes, b, base, d


def build():
    h = np.load(base / "h.npy")
    g = np.load(base / "eri.npy", mmap_mode="c")
    if g.shape != (102,) * 4 or any(d.orb_sym):
        raise ValueError("wrong problem")

    def mask(x):
        small = np.abs(x) < 1e-14
        loss = np.abs(x[small]).sum()
        x[small] = 0
        return loss

    dropped = mask(h) + 0.5 * sum(mask(x) for x in g)
    print("DROPPED", dropped, flush=True)
    if abs(dropped - 1.0763054671016152e-08) > 1e-14:
        raise ValueError("wrong integrals")
    return d.get_qc_mpo(
        h1e=h,
        g2e=g,
        ecore=float(np.load(base / "e_nuc.npy")),
        cutoff=1e-18,
        integral_cutoff=0,
        symmetrize=False,
        algo_type=MPOAlgorithmTypes.FastBlockedDisjointSVD,
        iprint=1,
    )


if __name__ == "__main__":
    cache = Path("run/sensitivity320.mpo")
    if sys.argv[1] == "build":
        if cache.exists():
            raise FileExistsError(cache)
        op = build()
        tmp = cache.with_suffix(".tmp")
        op.save_data(str(tmp))
        tmp.rename(cache)
    else:
        op = b.su2.MPO(102)
        op.load_data(str(cache))
        if op.n_sites != 102 or abs(op.const_e - 429.12240778933455) > 1e-9:
            raise ValueError("bad operator")
        for tag in sys.argv[1:]:
            contract(tag, op)
