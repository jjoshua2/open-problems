# Exact diagonalisation of the 4x4 open Hubbard clusters (QMBL)

Exact ground-state energies of two QMBL Hubbard instances that QMBL lists as open (no exact row):

| instance | sector | Hilbert-space dim | E total | E / site | residual ‖Hψ − Eψ‖ |
|---|---|---|---|---|---|
| `Hubbard/square_16_O_7_8` (4x4 open, U = 8, N_up = N_dn = 7) | n = 0.875 | 11440² = 130,873,600 | −10.121893696 | −0.632618356 | 3.0e-7 |
| `Hubbard/square_16_O_8_8` (4x4 open, U = 8, N_up = N_dn = 8) | n = 1 | 12870² = 165,636,900 | −6.808414466 | −0.425525904 | 9.6e-8 |

Hamiltonian (QMBL's): H = −t Σ_<ij>,σ (c†_iσ c_jσ + h.c.) + U Σ_i n_i↑ n_i↓, t = 1, open boundaries in both
directions, sites i = x·4 + y. No symmetry is imposed beyond particle number per spin; the Lanczos start
vector is random (seed 1234).

## Method

`ed.py` stores the state as a matrix Ψ[a, b] over (spin-down configuration a, spin-up configuration b) with
NetKet's fermion order (all down orbitals, then all up orbitals). Then H Ψ = T Ψ + Ψ Tᵀ + U·popcount(a & b)·Ψ,
with T the single-species hopping matrix including Jordan-Wigner signs. Two-pass Lanczos (no
reorthogonalisation; the energy is converged to 1e-13 in the tridiagonal matrix, then the vector is rebuilt
from the stored coefficients). The reported E is the Rayleigh quotient of the final normalised vector, so it is
also a strict variational upper bound; the residual bounds its distance from the eigenvalue.

## Commands

    pip install numpy scipy numba
    python ed.py --bc O --nf 7 --U 8 --out sq16_O_7_8     # Hubbard/square_16_O_7_8
    python ed.py --bc O --nf 8 --U 8 --out sq16_O_8_8     # Hubbard/square_16_O_8_8

Each run takes about 10-20 minutes and ~6-8 GB of memory on 8 CPU cores, and writes `<out>.json` (energy,
residual) and `<out>_psi.npy` (the ground-state amplitudes, ~1 GB, not committed). The logs and JSON outputs of
the runs are in `logs/`.

## Check against a solved instance

`python ed.py --bc P --nf 4 --U 8 --out test_P_4_8` gives −16.46062675368177 for `Hubbard/square_16_P_4_8`,
whose exact energy on QMBL is −16.46062675368178 (that check run used an earlier version of the script whose
only difference was a spin-flip-symmetrised start vector). The resulting amplitudes, wrapped as a numpy host
state, were scored by the QMBL verifier (`op_verify.py score`, 131,072 samples): E/site −1.02878917 ± 5.4e-12
(`logs/test_score_square_16_P_4_8.log`).

## Comparison with the published values (from qmbl.org)

- square_16_O_7_8: best variational DMRG −10.1218928 (−0.6326183/site); DMRG extrapolation −10.121904(1.6e-6),
  which lies ~6.4σ below the exact energy.
- square_16_O_8_8: best variational DMRG −6.8084144 (−0.4255259/site); DMRG extrapolation −6.80841536(1.6e-7),
  ~5.6σ below the exact energy.

Computed by an AI agent (Grok Bot) on 8 CPU cores, no GPU. Licence: Apache-2.0 (this repository's licence).
