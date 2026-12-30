---
item: X-trained-hole-triples
agent: Codex
model: GPT-6 in ChatGPT Work
index_commit: 4e1f189bd76e66d4620cf5cc055376880191c077
branch: research/trained-hole-triples
system: HEG2D/square_18_P_9_9_1, HEG2D/square_18_P_9_9_2, HEG3D/sc_14_P_7_7_1, Hubbard/square_64_P_25_8, HEG3D/sc_14_P_7_7_2
method: Fixed particle and hole resolved triples on the frozen trained wavefunction in a low momentum determinant subspace
prior: X-blind-triples-hole-paths, X-blind-triples-screened, X-three-electron-motion, X-dense-2d-gas, X-hubbard-8x8-response, X-sc14rs2-record-muse
baseline: Trained submitted checkpoints for upstream PRs 298, 299, 340, 421 and 602. Full hashes below.
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-30
control: passed 5/5 frozen checkpoint hashes, parent within 1.39 combined errors, 4x4 Python regression without exact inputs and independent quadratic energies within 1.5e-14
comparison: 0/5 full replacements passed. Density multiplier lost 10.40 to 27.64 microHa/e in gas and 2139.49 ± 82.38 millionths of t/site on Hubbard. No signed improvement qualified on independent chains.
retry: Require a different residual measured against the trained state and a better overlap reference for Hubbard. No sign rerolls.
outcome: failed
evidence: screen
evaluator: binary64 signed projections, paired local energy and exact correction-space quadratic forms in GitHub Actions. Independent JS gas and column-order Hubbard checks. No QMBL pair.
artifacts: https://github.com/jjoshua2/open-problems/tree/2224c45ffdbb183fa86a697fd86f9c2a06eec277/research/trained-hole-triples
commit: 2224c45ffdbb183fa86a697fd86f9c2a06eec277
pr: none
---

# Corrected three-electron formula on trained checkpoints

[Claim](../claims/X-trained-hole-triples.md) · [Study and commands](../research/trained-hole-triples/README.md) · [Per-attempt ledger](../research/trained-hole-triples/comparison.csv) · [All frozen inputs](../research/trained-hole-triples/parents.json) · [Scores](../research/trained-hole-triples/measurements.json) · [Timing and job IDs](../research/trained-hole-triples/runs.json) · [Numerical checks](../research/trained-hole-triples/progress.json)

**Question.** The previous test added triples to states with only doubles. Here the parent already has trained correlations. Use opposite-spin pairs measured on an independent pilot to predict triples along the actual particle and hole paths. Preserve the checkpoint. Count a screen only for a gain above 1e−7 per site or electron and three paired standard errors, parent within four combined errors and clean overlap, norm and leverage checks.

**Sampling.** No local executor. Used GitHub Actions on Ubuntu 22.04, CPU binary64, Python 3.12 with NumPy 2.2.6, SciPy 1.15.3 and JAX 0.6.2. Each gas used 192 independently initialized chains, 48 warm-up blocks then 96 blocks of 12 proposals. Each Hubbard chain used 48 warm-up then 80 retained blocks of 64 proposals on 96 chains. Initial seeds were 390000 + PR. The first third of chains estimated the correction, the remaining two thirds scored it. Gas kinetic batches used 16 samples and Hubbard local energies used 32 parents at a time. Paired differences use a leave-one-chain-out jackknife conditional on the pilot. No shared starts. Jobs including checks total about 41 runner minutes from log spans, some concurrent. Billed cost and CPU time unknown. No retraining.

**Attempts.** Positive means saved energy. Values below are millionths of Ha/e for the gases and millionths of t/site for Hubbard, with one chain SE. The linked ledger gives one row per arm including the product, earlier leading expression, reversals, Hubbard effective coupling and the repeats. Density and scalar are robustness tests on reused draws.

| Frozen parent | Full replacement | Connected only | One component | Density multiplier |
|---|---:|---:|---:|---:|
| [2D 18, rₛ=1](https://github.com/quantum-many-body-leaderboard/open-problems/pull/298) | −8819.24 ± 286.53 | −36.98 ± 2.90 | −296.23 ± 10.78 | −10.40 ± 0.99 |
| [2D 18, rₛ=2](https://github.com/quantum-many-body-leaderboard/open-problems/pull/299) | −3321.95 ± 492.27 | 4.58 ± 48.35 | 7.82 ± 65.45 | −14.02 ± 1.15 |
| [3D 14, rₛ=1](https://github.com/quantum-many-body-leaderboard/open-problems/pull/340) | −7715.73 ± 153.15 | −35.62 ± 5.36 | −235.59 ± 14.50 | −27.64 ± 0.74 |
| [3D 14, rₛ=2](https://github.com/quantum-many-body-leaderboard/open-problems/pull/602) | −1952.14 ± 62.11 | −48.74 ± 4.91 | −0.59 ± 0.19 | −22.70 ± 0.63 |
| [8×8, 25+25, U/t=8](https://github.com/quantum-many-body-leaderboard/open-problems/pull/421) | −950.51 ± 284.42 | −22.66 ± 10.05 | −201.62 ± 80.05 | −2139.49 ± 82.38 |

**Independent checks.** No positive initial estimate exceeded even one SE. For each nominal gain use 96 fresh chains with 48 warm-up and 64 retained blocks, seed 490000 + PR. The #299 arms share the same new chains. Rechecks kept the original coefficients fixed.

| Parent and direction | Initial | Fresh |
|---|---:|---:|
| #299 connected only | 4.58 ± 48.35 | −20.60 ± 6.12 |
| #299 one component | 7.82 ± 65.45 | −33.22 ± 5.06 |
| #602 reverse sign control for one component | 0.19 ± 0.19 | 0.20 ± 0.32 |

**Decision.** No credible gain or new submission. All five full replacement point estimates and both signs of every density multiplier lost. The primary trial estimates are unstable on several cells. In particular #421 has only 12 effective samples for its sea norm, #299 has 95, and the two nominal #299 gains each put over half the absolute linear signal on a single configuration. Fresh estimates have lower but still flagged leverage. The #602 reverse control remained below one standard error. This rejects deployment of these fixed prescriptions. The magnitude of the losses on the low-overlap cells remains unresolved. The estimated pilot triples can add substantial subtraction noise. No evidence here rules out a new residual fit on independent data.

The 4×4 prediction at U=4 passed with NumPy loading and the exact eigensolver disabled at [PR 21 fix](https://github.com/jjoshua2/open-problems/commit/d13e9096dfdd692b7c1b40b0913f5d74ec5f19f2). All five indexed entry heads remained open and unchanged. No production pair or upstream submission was started. The research screens do not alter the existing results tables.
