"""Follow-up only. Apply one variational sweep to two of the compressed states."""

import sys

from tight import contract, load
from train import d, from_tag, save

if __name__ == "__main__":
    tag = sys.argv[1]
    maximum = {"F90": 93, "A97": 106}[tag]
    op = load()
    state = from_tag(tag, dot=1)
    if state.center != 0:
        raise ValueError("unexpected center")
    state.load_tensor(0)
    state.tensors[0].normalize()
    state.save_tensor(0)
    state.unload_tensor(0)
    e = d.dmrg(
        op,
        state,
        n_sweeps=1,
        bond_dims=[maximum],
        noises=[0],
        thrds=[1e-11],
        iprint=1,
        tol=0.0,
        store_wfn_spectra=False,
    )
    print("ONE_SITE", e, flush=True)
    save(state, "P" + tag)
    contract("P" + tag, op)
