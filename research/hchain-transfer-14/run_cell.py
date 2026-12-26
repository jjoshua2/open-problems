"""Train, transfer and evaluate the fixed R=1.4 study. Run from a cell directory."""

import json
import math
import os
import sys
from pathlib import Path
from time import monotonic

import block2 as b
import numpy as np
from pyblock2.driver.core import DMRGDriver, MPOAlgorithmTypes, SymmetryTypes

t0 = monotonic()
instance = json.loads(Path("instance.json").read_text())
n = instance["n_sites"]
if n not in (70, 102) or instance["instance_id"] != f"Hchain/chain_{n}_O_R1.4_sto6g":
    raise ValueError("Wrong cell")
b.Random.rand_seed(1947)
base = Path("run")
driver = DMRGDriver(
    scratch=os.environ.get("MPSDIR", "run/tmp"),
    symm_type=SymmetryTypes.SU2,
    n_threads=int(os.environ.get("NT", "3")),
    stack_mem=1100 << 20,
)
driver.initialize_system(n_sites=n, n_elec=n, spin=0)


def operator(cut):
    return driver.get_qc_mpo(
        h1e=np.load(base / "h.npy"),
        g2e=np.load(base / "eri.npy", mmap_mode="c"),
        ecore=float(np.load(base / "e_nuc.npy")),
        iprint=1,
        integral_cutoff=min(1e-11, cut * 1e4),
        cutoff=cut,
        algo_type=MPOAlgorithmTypes.FastBlockedDisjointSVD,
    )


def load(tag, dot):
    state = driver.copy_mps(driver.load_mps(tag=tag, nroots=1), tag="COPY" + tag)
    if state.dot != dot:
        state = driver.adjust_mps(state, dot=dot)[0]
    if state.n_sites != n or (state.info.target.n, state.info.target.twos) != (n, 0):
        raise ValueError("Bad sector")
    return state


def sweep(op, state, tag, dims, noise, thresholds, tol):
    e = driver.dmrg(
        op,
        state,
        n_sweeps=len(dims),
        bond_dims=dims,
        noises=noise,
        thrds=thresholds,
        iprint=1,
        tol=tol,
        store_wfn_spectra=False,
    )
    _, dw, _ = driver.get_dmrg_results()
    driver.copy_mps(state, tag=tag)
    print("SAVED", tag, e, e / n, dw[-1], round(monotonic() - t0, 1), flush=True)


def contract(op, tag):
    state = load(tag, 1)
    z = driver.expectation(state, driver.get_identity_mpo(), state)
    if not abs(z - 1) < 2e-8:
        raise ValueError(z)
    e = driver.expectation(state, op, state) / z
    if not math.isfinite(e):
        raise ValueError(e)
    print("STORED", tag, z, e, e / n, round(monotonic() - t0, 1), flush=True)


def run():
    task = sys.argv[1]
    if task in ("train", "resume"):
        op = operator(1e-9)
        if task == "resume":
            state = load(sys.argv[2], 2)
        elif n == 70:
            state = driver.get_random_mps(
                tag="TRAIN", bond_dim=32, nroots=1, occs=[1.0] * n
            )
            sweep(
                op,
                state,
                "START",
                [16] * 4 + [28] * 4 + [40] * 4,
                [1e-4] * 7 + [1e-5] * 3 + [1e-6, 0],
                [1e-5] * 4 + [1e-6] * 4 + [1e-7] * 4,
                1e-6,
            )
            sweep(
                op,
                state,
                "D80",
                [60] * 2 + [80] * 3,
                [1e-6] * 2 + [1e-7, 0],
                [1e-8] * 5,
                1e-6,
            )
        else:
            state = load("P200", 2)
            sweep(op, state, "D80", [80] * 3, [1e-7, 0], [1e-8] * 3, 1e-6)
        for dim in (
            list(map(int, sys.argv[3:])) if task == "resume" else [121, 160, 200]
        ):
            reps = 4 if dim == 121 else 3
            sweep(op, state, "D" + str(dim), [dim] * reps, [0], [1e-10] * reps, 1e-7)
    elif task in ("prepare", "score", "polish", "sensitive"):
        where = base / "tight.mpo"
        if task == "prepare":
            op = operator(1e-17)
            op.save_data(str(base / "tight.partial"))
            (base / "tight.partial").rename(where)
            return
        if task == "sensitive":
            op = operator(1e-18)
        else:
            op = b.su2.MPO(n)
            op.load_data(str(where))
            if (
                op.n_sites != n
                or abs(op.const_e - float(np.load(base / "e_nuc.npy"))) > 1e-9
            ):
                raise ValueError("Wrong operator")
        if task == "polish":
            state = load("D200", 1)
            sweep(op, state, "FINAL", [200], [0], [1e-11], 0.0)
            contract(op, "FINAL")
        else:
            for tag in sys.argv[2:]:
                contract(op, tag)
    else:
        raise ValueError(task)


if __name__ == "__main__":
    run()
