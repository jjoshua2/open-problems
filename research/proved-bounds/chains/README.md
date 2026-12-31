# Floors for J1-J2 chains by coarse graining

A cluster bound on a chain gets better with the number of sites, but the matrices double with each one. Here the middle
of the block is compressed. The method follows Kull, Schuch, Dive and Navascues, "Lower bounds on ground-state energies of local
Hamiltonians through the renormalization group" (Phys. Rev. X 14, 021008, 2024); the solver and the check are our own.

## The theorem

Take a translation-invariant state rho on a ring of N sites, for example the ground state averaged over translations. Let W_k be any real matrix that maps k sites
to a space V_k, and rho_k the state of k + 2 neighbouring sites with W_k applied to the middle k. If each W can be grown from either side,

    W_{k+1} = L_k (1 x W_k) = R_k (W_k x 1),

then removing the right-hand site of rho_{k+1}, or the left-hand one, gives something that rho_k already determines. So for any symmetric matrices X_k and Y_k

    energy per site = lambda + sum over k of tr(rho_k S_k),

where S_1 holds the bond energy of three sites minus lambda, and S_k collects -X_k x 1 - 1 x Y_k and the terms with X_{k+1}, Y_{k+1} seen
through R_k and L_k. If S_k >= -e_k for each k, the energy per site is at least lambda - sum e_k |W_k|^2. It holds on every ring with at least K + 2 sites,
for K levels, and on the infinite chain.

The maps come from a matrix product state (`state.py`), so a good approximate ground state guides the proof. A poor one would only make the
bound weaker. `search.py` finds X and Y (alternating directions, floating point, started from the state's own rho_k).

## The check: `proof.py`

It uses double precision with an allowance. W_{k+1} is defined by L_k. The difference to the version with R_k is bounded from small matrices and charged with |X|. Each S_k is
shifted until its Cholesky factorisation succeeds; the shift, the residual and an allowance for rounding are charged. The stored numbers are taken as exact.

`check_identity.py` tests the theorem with the exact ground state of a 14-site ring: both sides agree to 13 digits.

    python3 state.py 0.6 12
    python3 search.py 0.6 12 28 3000 solution.npz
    python3 export.py 0.6 12 28 solution.npz certificates/j0.6.npz
    python3 proof.py certificates/j0.6.npz
