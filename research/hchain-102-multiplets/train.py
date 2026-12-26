"""STO-6G spin-adapted two-site training, evaluated by contracting saved tensors."""

import os
import time
from pathlib import Path

import block2 as b
import numpy as np
from pyblock2.driver.core import DMRGDriver, MPOAlgorithmTypes, SymmetryTypes

b.Random.rand_seed(1947)
base = Path("run")
t0 = time.time()
n = 102
d = DMRGDriver(
    scratch=os.environ.get("MPSDIR", "run/tmp"),
    symm_type=SymmetryTypes.SU2,
    n_threads=int(os.environ.get("NT", "5")),
    stack_mem=2 << 30,
)
d.initialize_system(n_sites=n, n_elec=n, spin=0)


def build(cut):
    t = time.time()
    mpo = d.get_qc_mpo(
        h1e=np.load(base / "h.npy"),
        g2e=np.load(base / "eri.npy", mmap_mode="c"),
        ecore=float(np.load(base / "e_nuc.npy")),
        iprint=1,
        integral_cutoff=min(1e-11, cut * 1e4),
        cutoff=cut,
        algo_type=MPOAlgorithmTypes.FastBlockedDisjointSVD,
    )
    print("OPERATOR", cut, round(time.time() - t, 1), flush=True)
    return mpo


def save(ket, tag):
    d.copy_mps(ket, tag=tag)
    print("SAVED", tag, round(time.time() - t0, 1), flush=True)


def optimize(ket, mpo, tag, dims, noises, thresholds, tol):
    t = time.time()
    e = d.dmrg(
        mpo,
        ket,
        n_sweeps=len(dims),
        bond_dims=dims,
        noises=noises,
        thrds=thresholds,
        iprint=1,
        tol=tol,
        store_wfn_spectra=False,
    )
    ds, dws, es = d.get_dmrg_results()
    save(ket, tag)
    print("RESULT", tag, e, e / n, dws[-1], round(time.time() - t, 1), flush=True)


def from_tag(tag, dot=2):
    ket = d.copy_mps(d.load_mps(tag=tag, nroots=1), tag="WORK" + tag)
    if ket.dot != dot:
        ket = d.adjust_mps(ket, dot=dot)[0]
    return ket


if __name__ == "__main__":
    mpo = build(1e-9)
    ket = d.get_random_mps(tag="KET", bond_dim=32, nroots=1, occs=[1.0] * n)
    optimize(
        ket,
        mpo,
        "L40",
        [16] * 4 + [28] * 4 + [40] * 4,
        [1e-4] * 7 + [1e-5] * 3 + [1e-6, 0],
        [1e-5] * 4 + [1e-6] * 4 + [1e-7] * 4,
        1e-6,
    )
    optimize(
        ket, mpo, "L80", [60] * 2 + [80] * 3, [1e-6] * 2 + [1e-7, 0], [1e-8] * 5, 1e-6
    )
    optimize(
        ket, mpo, "L132", [112] * 2 + [132] * 3, [1e-7] * 2 + [0], [1e-9] * 5, 1e-6
    )
