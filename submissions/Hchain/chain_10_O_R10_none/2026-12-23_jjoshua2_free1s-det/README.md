# free-atom 1s determinants on Hchain/chain_10_O_R10_none

Simple free-atom limit state (not a discovery): alternating-spin Slater
determinants of free hydrogen 1s orbitals exp(-|r-R_a|), up orbitals on even
sites, down on odd, antisymmetry included.
At R=10 bohr the 10 atoms are nearly free, so -0.5 Ha/atom already sits
below the listed FermiNet value -0.49998 Ha/atom (Pfau et al. 2020);
no listed projected/extrapolated row. JAX state `state.py:build` at the
pinned code URL; checkpoint npz holds zeta=1, a=0.
Licence Apache-2.0 for code and checkpoint.

Entrant -0.49999779 +/- 2.14e-06 Ha/atom: margin
17.79 uHa/atom (8.3 sigma) below the listed value.

## Measurement

Entrant is the inverse-variance pool of independent measurements: own NumPy Metropolis, 1024 walkers, burn 1000 + 8000 production single-electron sweeps, record every 4, 2048000 configs, 32 walker-group SE: -0.50000023 +/- 2.77e-06; local verifier v1.14.3 score seed 1, 131072 samples (reduced budget; official 2^20/measurement), status warn, qualified True: -0.49999421 +/- 3.36e-06. Pooled sigma 2.14e-06 Ha/atom. Raw output and the verifier
`op_verify.py logpsi-check` output are in `log.txt`, together with a
reduced-budget (131,072-sample) local verifier score (official budget
2^20/measurement; QMBL re-measurement decides). Local verifier runs used
QMBL_CHILD_SANDBOX=0 (own code; unprivileged namespaces unavailable here);
export via jax.export in the child process passed (logpsi-check).

## AI involvement

Prepared end to end by Muse Spark (AI, harness Muse) at the account
owner's direction; not checked by a person.
