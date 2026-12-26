"""One tight variational sweep with per-bond rank ceilings in block2 0.5.4."""

import sys

import block2 as b
from tight import load
from train import d, from_tag, save
from trial import levels, tags

if __name__ == "__main__":
    tag = sys.argv[4]
    if tag not in tags:
        raise ValueError(tag)
    bounds = levels(tag)
    op = load()
    if abs(op.const_e - 429.12240778933455) > 1e-9:
        raise ValueError("wrong Hamiltonian")
    state = from_tag(tag, dot=1)
    if state.center != 0:
        raise ValueError("expected left center")
    state.load_tensor(0)
    state.tensors[0].normalize()
    state.save_tensor(0)
    state.unload_tensor(0)
    d.dmrg(
        op,
        state,
        n_sweeps=-1,
        bond_dims=[max(bounds)],
        noises=[0],
        thrds=[1e-11],
        decomp_type="PureSVD",
        iprint=1,
        store_wfn_spectra=False,
    )
    solver = d._dmrg
    # In the forward direction block2 also reads the last, trivial bond.
    solver.site_dependent_bond_dims = b.VectorVectorUBond([b.VectorUBond(bounds + [1])])
    solver.me.init_environments(False)
    energy = solver.solve(1, True, 0.0, 0)
    print("SWEEP_MINIMUM", energy, flush=True)
    save(state, "H" + tag)
