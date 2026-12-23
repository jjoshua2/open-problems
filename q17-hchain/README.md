# Stretched hydrogen chains: free-atom 1s determinants

Simple limit state for `Hchain/chain_{4,6,8,10}_O_R{10,15}_none`
(open chain, basis-free/continuum, R in bohr, energies Ha/atom incl.
nuclear repulsion). This is deliberately the simple free-atom limit,
not a discovery: at 10-15 bohr the atoms are nearly free, so
-0.5 Ha/atom already sits below the listed FermiNet values
(Pfau et al. 2020).

State (`state.py:build`, JAX, verifier continuum convention: up
electrons first, protons at (0,0,I*R)):

    Psi = det_up[exp(-zeta|r_i-R_a|)] det_down[exp(-zeta|r_i-R_b|)]
          * exp(sum_{i<j} a exp(-r_ij/L))

Up orbitals on even sites, down on odd (alternating spins),
antisymmetry included. zeta = 1. a = 0 for the 6/8/10-atom rows;
a = -0.8, L = 1.5 (small pair/polarization factor) for the 4-atom
rows. Per-instance checkpoints in `params/` (npz scalars
zeta, a, L, N, R).

Own measurement (results_free1s.json, results_pair.json): direct
Metropolis sampling of |Psi|^2, 1024 walkers, burn 1000 + 8000
production single-electron sweeps, record every 4 (2,048,000
configs/cell), 32 walker-group standard errors. Exact check:
N=1 local energy = -0.5 identically.

Prepared by Muse (AI) at the account owner's direction.
Licence: Apache-2.0 (code and checkpoints).
