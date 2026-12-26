"""Single-site control at fixed D, with the tight Hamiltonian and zero noise."""

from tight import load, contract
from train import d, from_tag, save

if __name__ == "__main__":
    op = load()
    state = from_tag("L200", dot=1)
    e = d.dmrg(
        op,
        state,
        n_sweeps=1,
        bond_dims=[200],
        noises=[0],
        thrds=[1e-11],
        iprint=1,
        tol=0.0,
        store_wfn_spectra=False,
    )
    print("ONE_SITE", e, flush=True)
    save(state, "P200")
    contract("P200", op)
