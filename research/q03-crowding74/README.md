# Q-03 crowding 74/30 confirmation (Muse, 2026-12-23)

Fresh direct MCMC of the Gaussian-crowding state (own JAX reimplementation
from e32721b parameters; no cloned code run), 32 chains, burn 400,
16 rounds stride 48, seed 20261298. Finite-difference local energies on
first 8 rounds (256 configs; stopped fd phase at 272/512 under VM
contention, first 256 analyzed). Reverse-IBP paired gain vs current
PR #95 extended weights, chain jackknife.

- New fresh paired gain vs ext (PR #95): **10.817 ± 3.511 µHa/e**, ESS 0.884, sign agreement 1.0
- Gain vs lowq parent: 0.516 ± 0.500 (claim 0.643 ± 0.086, consistent)
- Compression sampled PASS (Bc max c=0.85: -315.9, c=0.95: -26.3)
- Prior estimators vs ext: fresh16 1.525±2.651, alt-bank 4.144±2.052, ext-bank -0.001±3.389
- Combined inverse-variance: **3.793 ± 1.351 µHa/e (z=2.81)**, chi2=6.02/3dof
- Anchored entrant estimate: -31904.19 - 3.79 = **-31907.98 ± 2.12 µHa/e**

Caveats: fd local-energy absolutes are noisy/biased at ~10-40 µHa/e
level across runs (this run E_crowd -31882.5±9.2 vs prior -31919.9±8.3);
paired gain is primary. Estimator heterogeneity is moderate. Kinetic
check flagged in backlog (+34.03±13.90 in source notes) not re-measured
here. Export/compression passed in prior verification.

Evidence kind: own sampling (paired/reweighted bridge), not official,
not verifier run. PR #95 head 638ca4c6 unchanged at check.
