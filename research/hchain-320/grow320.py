"""Use the sibling H102 environments and operator to continue from P256."""

import sys

from continue_run import filtered
from tight import contract, load
from train import d, from_tag, optimize, save

if __name__ == "__main__":
    if sys.argv[1] == "grow":
        op = filtered()
        state = from_tag("P256")
        if (state.n_sites, state.info.target.n, state.info.target.twos) != (
            102,
            102,
            0,
        ):
            raise ValueError("expected H102 singlet")
        optimize(state, op, "L320", [320] * 3, [0], [1e-10] * 3, 1e-7)
    elif sys.argv[1] == "polish":
        op = load()
        state = from_tag("L320", dot=1)
        e = d.dmrg(
            op,
            state,
            n_sweeps=1,
            bond_dims=[320],
            noises=[0],
            thrds=[1e-11],
            iprint=1,
            tol=0.0,
            store_wfn_spectra=False,
        )
        print("ONE_SITE", e, flush=True)
        save(state, "P320")
        contract("P320", op)
    else:
        raise ValueError(sys.argv[1])
