"""Run from the existing H102 R1 work directory with the original scripts on PYTHONPATH."""

import sys

import numpy as np
from tight import contract, load
from train import MPOAlgorithmTypes, base, d, from_tag, optimize, save


def filtered():
    h = np.load(base / "h.npy")
    g = np.load(base / "eri.npy", mmap_mode="c")
    if g.shape != (102,) * 4:
        raise ValueError("wrong shape")
    if any(d.orb_sym):
        raise ValueError("expect trivial orbital symmetry")

    def prune(block):
        mask = np.abs(block) < 1e-11
        value = np.abs(block[mask]).sum()
        block[mask] = 0
        return value

    loss = prune(h) + 0.5 * sum(prune(x) for x in g)
    print("integral cutoff error =", loss, flush=True)
    if abs(loss - 3.0371708863059334e-6) > 1e-12:
        raise ValueError("wrong integrals")
    return d.get_qc_mpo(
        h1e=h,
        g2e=g,
        ecore=float(np.load(base / "e_nuc.npy")),
        cutoff=1e-9,
        integral_cutoff=0,
        symmetrize=False,
        algo_type=MPOAlgorithmTypes.FastBlockedDisjointSVD,
        iprint=1,
    )


if __name__ == "__main__":
    if sys.argv[1] == "grow":
        op = filtered()
        state = from_tag("P200")
        optimize(state, op, "L256", [256] * 3, [0], [1e-10] * 3, 1e-7)
    elif sys.argv[1] == "polish":
        op = load()
        state = from_tag("L256", dot=1)
        e = d.dmrg(
            op,
            state,
            n_sweeps=1,
            bond_dims=[256],
            noises=[0],
            thrds=[1e-11],
            iprint=1,
            tol=0.0,
            store_wfn_spectra=False,
        )
        print("ONE_SITE", e, flush=True)
        save(state, "P256")
        contract("P256", op)
    else:
        raise ValueError(sys.argv[1])
