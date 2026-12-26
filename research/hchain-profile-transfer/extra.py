"""Follow-up at 1.8 bohr. Use one common warm start and the frozen H70 caps."""

import json
import math
import os
import sys
from pathlib import Path

import block2 as b
import numpy as np
from pyblock2.driver.core import DMRGDriver, MPOAlgorithmTypes, SymmetryTypes
from sweep import here, limits, sweep

n = 70
base = Path("run")
nuclear = float(np.load(base / "e_nuc.npy"))
if (
    abs(nuclear - 149.0547627970345) > 1e-9
    or json.loads(Path("instance.json").read_text())["instance_id"]
    != "Hchain/chain_70_O_R1.8_sto6g"
):
    raise ValueError("wrong cache")
b.Random.rand_seed(1947)
d = DMRGDriver(
    scratch=os.environ["MPSDIR"],
    symm_type=SymmetryTypes.SU2,
    n_threads=int(os.environ["NT"]),
    stack_mem=1100 << 20,
)
d.initialize_system(n_sites=n, n_elec=n, spin=0)


def operator(tight, repeat=False):
    filename, cut = (
        ("repeat.mpo", 1e-18)
        if repeat
        else (("tight.mpo", 1e-17) if tight else ("transfer.mpo", 1e-9))
    )
    path = base / filename
    if not path.exists():
        op = d.get_qc_mpo(
            h1e=np.load(base / "h.npy"),
            g2e=np.load(base / "eri.npy", mmap_mode="c"),
            ecore=nuclear,
            iprint=1,
            integral_cutoff=min(1e-11, cut * 1e4),
            cutoff=cut,
            algo_type=MPOAlgorithmTypes.FastBlockedDisjointSVD,
        )
        tmp = path.with_suffix(".tmp")
        op.save_data(str(tmp))
        tmp.rename(path)
    op = b.su2.MPO(n)
    op.load_data(str(path))
    if op.n_sites != n or abs(op.const_e - nuclear) > 1e-9:
        raise ValueError("wrong operator")
    return op


def load(tag, dot):
    state = d.copy_mps(d.load_mps(tag=tag, nroots=1), tag="COPY" + tag)
    if state.dot != dot:
        state = d.adjust_mps(state, dot=dot)[0]
    if (state.n_sites, state.info.target.n, state.info.target.twos) != (n, n, 0):
        raise ValueError("wrong state")
    return state


def prepare():
    op = operator(False)
    state = load("FINAL", 2)
    if state.center != 0:
        raise ValueError("expected left boundary")
    d.dmrg(
        op,
        state,
        n_sweeps=5,
        bond_dims=[120, 160, 200, 200, 200],
        noises=[0],
        thrds=[1e-10] * 5,
        tol=0.0,
        iprint=1,
        store_wfn_spectra=False,
    )
    if state.center != n - 2:
        raise ValueError("expected right boundary")
    d.copy_mps(state, tag="START")
    print("SAVED START", flush=True)


def score(tags, repeat=False):
    op = operator(True, repeat)
    for tag in tags:
        state = load(tag, 1)
        z = d.expectation(state, d.get_identity_mpo(), state)
        if not abs(z - 1) < 2e-8:
            raise ValueError(z)
        e = d.expectation(state, op, state) / z
        if not math.isfinite(e):
            raise ValueError(e)
        print("STORED", tag, z, e, e / n, flush=True)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "start":
        prepare()
    elif mode == "operator":
        operator(True)
    elif mode in ("score", "repeat"):
        score(sys.argv[2:], mode == "repeat")
    elif mode in ("F", "A", "S"):
        sweep(
            b,
            d,
            operator(False),
            load("START", 2),
            limits(here / "70/caps.csv", mode, n),
            False,
            mode,
        )
    else:
        raise ValueError(mode)
