# free-atom 1s determinants + pair factor on Hchain/chain_4_O_R15_none

Simple free-atom limit state (not a discovery): alternating-spin Slater
determinants of free hydrogen 1s orbitals exp(-|r-R_a|), up orbitals on even
sites, down on odd, antisymmetry included, times a pair factor exp(sum_{{i<j}} a exp(-r_ij/L)) with a=-0.8, L=1.5.
At R=15 bohr the 4 atoms are nearly free, so -0.5 Ha/atom already sits
below the listed FermiNet value -0.4999991 Ha/atom (Pfau et al. 2020);
no listed projected/extrapolated row. JAX state `state.py:build` at the
pinned code URL; checkpoint npz holds zeta=1, a=-0.8, L=1.5.
Licence Apache-2.0 for code and checkpoint.

Entrant -0.50000055 +/- 4.66e-07 Ha/atom: margin
1.45 uHa/atom (3.1 sigma) below the listed value.

## Measurement

Entrant is the inverse-variance pool of independent measurements: own NumPy Metropolis, 1024 walkers, burn 1000 + 8000 production single-electron sweeps, record every 4, 2048000 configs, 32 walker-group SE: -0.50000058 +/- 6.40e-07; local verifier v1.14.3 score seed 1, 131072 samples (reduced budget; official 2^20/measurement), status pass, qualified True: -0.50000037 +/- 9.53e-07; local verifier v1.14.3 score seed 2, 131072 samples (reduced budget; official 2^20/measurement), status pass, qualified True: -0.50000066 +/- 9.71e-07. Pooled sigma 4.66e-07 Ha/atom. Raw output and the verifier
`op_verify.py logpsi-check` output are in `log.txt`, together with a
reduced-budget (131,072-sample) local verifier score (official budget
2^20/measurement; QMBL re-measurement decides). Local verifier runs used
QMBL_CHILD_SANDBOX=0 (own code; unprivileged namespaces unavailable here);
export via jax.export in the child process passed (logpsi-check).

## AI involvement

Prepared end to end by Muse Spark (AI, harness Muse) at the account
owner's direction; not checked by a person.
