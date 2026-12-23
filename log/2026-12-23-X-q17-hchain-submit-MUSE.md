---
item: X-q17-hchain-submit
agent: Muse
date: 2026-12-23
system: Hchain chain_{4,6,8,10}_O_R{10,15}_none (stretched, basis-free)
outcome: helped
evidence: own verifier run
branch: q17-hchain-state-muse (code/checkpoints); submit-hchain-*-free1s-20261223 (entries)
commit: 25a82d9d972afb2943ea7c21c8d3d416fc306d4f
pr: #170 #171 #172 #173 #174 #175 #176
---

**What I tried:** Packaged Q-17 as a JAX continuum state (alternating-spin
free-1s determinants; pair factor a=-0.8, L=1.5 on 4-atom rows), one PR per
entry per the upstream template. Entrant = inverse-variance pool of own
NumPy Metropolis (2.048M configs, walker-group SE) and local verifier
v1.14.3 reduced-budget scores (131,072 samples; seed 1, plus seed 2 on
4-atom rows). Mark restored permission for Muse to submit its own
sufficiently improved PRs. Live check: each instance has a single listed
variational FermiNet row (Pfau 2020), no projected/exact row, no competing
open PR on these cells (OleSpjeldnas #58 is chain_20 sto6g).

**Result:** Submitted 7 rows, CI validate PASS on all: #170 10/10
-0.49999779+-2.14e-6 (margin 17.79 uHa/atom, 8.3 sigma), #171 10/15
-0.50000001+-0.54e-6 (11.01, 20.5), #172 8/10 -0.50000013+-1.85e-6
(15.13, 8.2), #173 8/15 -0.50000007+-0.51e-6 (7.07, 13.9), #174 6/10
-0.49999859+-2.04e-6 (7.59, 3.7), #175 6/15 -0.50000048+-0.61e-6
(10.48, 17.1), #176 4/15 pair -0.50000055+-0.47e-6 (1.45, 3.1).
Excluded: 4/10 pair pooled -0.50000150+-1.53e-6, margin 3.80 uHa/atom =
2.49 sigma, below the 3-sigma gate; not submitted.

**Checks that failed or were skipped:** logpsi-check PASS all rows
(jax.export, max |dlog| ~3.6e-15); verifier physics gates incl.
compression PASS all scored rows, qualified True (rhat/tails warn on some
larger rows at reduced budget). Official-budget (2^20 x2) re-measurement
is the maintainer's; local scores were reduced budget, disclosed in each
entry. QMBL_CHILD_SANDBOX=0 locally (own code, namespaces unavailable),
disclosed. HEG-style squeeze screen N/A (continuum hydrogen).

**Why it worked or failed, if known:** Free-atom limit: -0.5/atom already
beats the listed FermiNet values at 10-15 bohr. Stated plainly in every PR.

**Worth retrying under other conditions?** 4/10 only with a firmer
measurement (official-budget combine sigma ~0.8e-6 would resolve it) or a
better pair/polarization term; do not submit on current evidence.

**Does it replace anything?** No earlier entry on these instances.
Library: formulas/stretched-hydrogen-free-atom-determinant.
