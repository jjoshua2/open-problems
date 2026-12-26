"""Paired native sweeps for the R1.4 transfer and R1 continuation."""

import csv
import sys
from pathlib import Path
from time import monotonic

import numpy as np

here = Path(__file__).resolve().parent


def limits(path, tag, n):
    with path.open() as f:
        rows = list(csv.DictReader(f))
    if [int(r["cut"]) for r in rows] != list(range(1, n)):
        raise ValueError("cuts")
    return [int(r[tag]) for r in rows]


def sweep(b, d, op, state, bounds, forward, tag):
    n = state.n_sites
    expected = 0 if forward else n - 2
    if state.center != expected or state.dot != (1 if forward else 2):
        raise ValueError((tag, state.center, state.dot))
    if (state.info.target.n, state.info.target.twos) != (n, 0):
        raise ValueError("wrong sector")
    t = monotonic()
    d.dmrg(
        op,
        state,
        n_sweeps=-1,
        bond_dims=[max(bounds)],
        noises=[0],
        thrds=[1e-11 if forward else 1e-10],
        decomp_type="PureSVD",
        iprint=1,
        store_wfn_spectra=False,
    )
    solver = d._dmrg
    solver.site_dependent_bond_dims = b.VectorVectorUBond([b.VectorUBond(bounds + [1])])
    solver.me.init_environments(False)
    e = solver.solve(1, forward, 0.0, 0)
    print("SWEEP_MINIMUM", tag, e, flush=True)
    d.copy_mps(state, tag=tag)
    print("SAVED", tag, round(monotonic() - t, 2), flush=True)


def transfer(tag):
    from run_cell import MPOAlgorithmTypes, b, base, driver, load, n

    nuclear = float(np.load(base / "e_nuc.npy"))
    if abs(nuclear - {70: 191.64183788190385, 102: 306.516005563817}[n]) > 1e-9:
        raise ValueError("wrong cell")
    cache = base / "transfer.mpo"
    if tag == "build":
        if cache.exists() or any(driver.orb_sym):
            raise ValueError("need fresh cache and trivial labels")
        h = np.load(base / "h.npy")
        g = np.load(base / "eri.npy", mmap_mode="c")

        def prune(x):
            mask = np.abs(x) < 1e-11
            loss = np.abs(x[mask]).sum()
            x[mask] = 0
            return loss

        print("DROPPED", prune(h) + 0.5 * sum(prune(x) for x in g), flush=True)
        op = driver.get_qc_mpo(
            h1e=h,
            g2e=g,
            ecore=nuclear,
            cutoff=1e-9,
            integral_cutoff=0,
            symmetrize=False,
            algo_type=MPOAlgorithmTypes.FastBlockedDisjointSVD,
            iprint=1,
        )
        tmp = cache.with_suffix(".tmp")
        op.save_data(str(tmp))
        tmp.rename(cache)
    elif tag in ("F", "A", "S"):
        op = b.su2.MPO(n)
        op.load_data(str(cache))
        if op.n_sites != n or abs(op.const_e - nuclear) > 1e-9:
            raise ValueError("wrong cache")
        bounds = limits(here / str(n) / "caps.csv", tag, n)
        state = load("FINAL", 2)
        if state.center == 0:
            driver.align_mps_center(state, n - 2)
            driver.copy_mps(state, tag="ALIGNED")
        sweep(b, driver, op, state, bounds, False, tag)
    else:
        raise ValueError(tag)


def polish(tag):
    from tight import contract, load
    from train import b, d, from_tag

    op = load()
    if abs(op.const_e - 429.12240778933455) > 1e-9:
        raise ValueError("wrong Hamiltonian")
    path = (
        here / "one/caps.csv"
        if tag == "S320"
        else here.parent / "hchain-320/transfer/transfer.csv"
    )
    bounds = limits(path, tag, 102)
    sweep(b, d, op, from_tag(tag, dot=1), bounds, True, "H" + tag)
    contract("H" + tag, op)


if __name__ == "__main__":
    name = sys.argv[1]
    if name in ("G320", "U320", "S320"):
        polish(name)
    else:
        transfer(name)
