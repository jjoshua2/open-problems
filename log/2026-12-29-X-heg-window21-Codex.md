---
item: X-heg-window21
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: refit
core_hours: 52.54
gain: 0.1423%
date: 2026-12-29
index_commit: e28588317f3f1f7376c3d757ea7cd17dcf879a8d
system: HEG2D/square_21_P_21_0_30
method: Polarized three-round liquid, angular transfer and nonlinear density stars with signed two-sided controls
prior: N-09, X-heg-range-direct, V-135, F-163 and X-refit-21p30-rounds-verifier-muse
baseline: PR 38 unchanged 04ac32204f88850e20308e3674d1ec515b9dc87f, matched research pair -32047.635 ± .553 µHa/e. Separate matched rounds refit.
control: Passed entry logpsi-check, both upstream kinetic checks and both start strata. Short radial version had unreliable SE. Coarse curvature control missed a derivative threshold.
comparison: +14.934 ± .569 µHa/e over #38 on matched research pairs. Fresh local upstream pair on our entry -32062.691 ± .140. Research-only curvature candidate +.250 ± .047 raw bridge over our entry.
retry: Run fresh plain 2.10.0 and unmodified upstream pairs on 193d1f0d, review both in-pair crowded starts and independently retrain the matched controls.
outcome: mixed
evidence: own verifier run
evaluator: Unmodified upstream 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be for #657. Other measurements identified separately below.
artifacts: https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/README.md
branch: codex/heg-window21
commit: 17b162f2e11af2145afe203deb379224cd5573bf
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/657
---

**Decision.** The new [four-shell entry](https://github.com/quantum-many-body-leaderboard/open-problems/pull/657) is open at 79f46cfbc85c92e5dd0c4161c8c3debfad4f61c7. [#38](https://github.com/quantum-many-body-leaderboard/open-problems/pull/38) is untouched. Validation and dispatch passed. Our new local upstream measurement is 45.561 ± .306 µHa/e below the listed [#7](https://github.com/quantum-many-body-leaderboard/open-problems/pull/7) at −32017.130 ± .272. This margin describes our own run, pending QMBL. The distinct V-135 estimate −32057.9 ± .5 had kinetic warnings. No experimental refit was pushed to a measured branch.

**Scope and provenance.** Periodic square, 21 up and zero down, radius 30, CPU float64 throughout new calculations. AMD Ryzen 9 5950X, four cores at nice 19, OpenBLAS one, no GPU. [Replay](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/replay.md) gives exact commands. [Cost](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/data/runtime.json) includes failed launches with timing and excludes orchestration. The pre-start.sh index_commit is the parent of reservation cdfdf93d3. It is not a retroactive startup receipt. The [claim](../claims/X-heg-window21.md) preserves later starts. A [private launcher](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/physics-start.sh) prints the current briefing and exports a private verifier. The final research pair ran from a frozen input copy at 84e6ac9a942531b7547545873a3bfbc7106821e5. Index a50e6b55a332f838e7aafaaa5e399feb34f27368 introduced 2.10.0 during this pair. Kept its historical pin unchanged. The standalone crowd checks used the 4bce73001984bd2b415aac4392d98d21a3822919 briefing and verifier 248067cfa4da20afa2d92c50c1670c1254aa2b9b. Refreshed after the measurements, no new overlap. X-rounds-liquid-21 explicitly excludes this density.

**Controlled attempts.** [One row per fit, fresh bank, derivative attempt and signed comparison](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/measurements.md) including seeds, lengths and errors. Linked cards supply the raw sums, checks, code hashes and start and time diagnostics. [All frozen verifier evidence](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/README.md) includes scorecards, plans, entry and summary files. Gains mean baseline minus candidate in µHa per electron. Do not assign a paired SE to an absolute energy.

| Attempt | Baseline, holdout and effect | Interpretation |
|---|---|---|
| [Transfer](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/angular.md) | Both triangular windows as fitted on 128 cost 9.230 ± .045. Refit on fresh rounds data saved .101 ± .003. | Held-out positive tilt with target and parent checks. Initial interactive import failed, file-based command passed. |
| [Triangle fields](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/data/triadscores.json) | Distinct triangles above pair shells +.00784 ± .00096 | Finite reweighting only. |
| [Shell controls](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/interpolation.md) | Over transferred parent +.209 ± .040 raw bridge, +.259 ± .011 signed. Over equal refit +.061 ± .021 raw bridge, +.0588 ± .0035 signed. | Both held-out starts agree. Failed refit FD and star log Hessian retained, alternate signed AD passed. |
| [Short splines](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/density.md) | Regular over star +.026 ± .069 raw bridge, +.188 ± .015 signed | Unreliable absolute error. Includes failed tied and unconstrained trials. Star2 missed signed AD and the shifted test. |
| [Crowded starts](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/verification.md) | 96 × 1024 sweeps per trial after 2048 burn, seeds 21990001 and 21990002. Both escaped. | Original star run stopped saving metadata, exact same arrays recovered. Kinetic stress discrepancies on artificial inputs remain. |
| [Interpolation](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/interpolation.md) | Five isolated changes. Scalar alone cost 1.865 ± .041 signed, the larger joint steps missed Hill >2. | Quarter joint and motion trials failed derivative tests. Diagnostic only. Initial stencil stop and exclusive-file retry retained. |
| [Pair curvature](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/curvature.md) | Two fresh 60-step refits. Coarse failed. Extended vs star on 4 × 131072 new draws gave +.128 ± .107 separate, +.250 ± .047 raw bridge, +.287 ± .007 signed | Direct signed variance concentrated. Independent guide and both starts positive. Effect of penalty alone unresolved. |
| [Order](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/order.md) | S25 +.003340 ± .000024 and S26 −.005849 ± .000030. Orthogonal sixth harmonic −2.87 SE. | Finite square only. |

**Residual band check.** [Existing banks 21990814 and 21990815](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/data/bandPrice.json), each 64 × 2048 after 2048 burn, confirm the signs of three density gradients in both verifier cards. A post-hoc finite tilt with coefficient .003 saved .001325 ± .000095, doubling it cost .000585 ± .000190. Too small for the .03 gate. [Offline pair audit](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/audit21.py) independently recovers the full-pair means and preserves the unreliable errors.

**Verifier attempts in order.** For each full row the seeds correspond to two separate scorecards. The first sampler is all-electron Metropolis with analytic kinetic energy. The second moves one electron at a time and uses finite differences. Each has 128 × 512 retained with 21 moves per draw, burn 2,000 then 42,000, chunk 2. All full runs evaluated their packaged JAX states on CPU. Research 2.6.2 uses scorer 9d3ac1701450cee06016a8e7cb9c863ca7537dc0 with three workers. Upstream uses scorer 83528b6f with no research worker option. The published state SHA-256 is d2c85b4d4c0d672e631fdacb5a6729e2397dafe4d1b7d86ed141d14c913eba92.

| State and scorer | Seed | Requested / completed | Estimate ± SE (µHa/e) | Checks and card |
|---|---|---|---:|---|
| Rounds 2.6.2 probe | 9122901 | amplitude probe | — | [Passed](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/replay.md). No energy claim. |
| Rounds 2.6.2 short | 9122902 | 4096 / 4096, 128 × 32 | −32062.15 ± .67 | [R-hat failure](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/data/roundsscreen.json) |
| Rounds 2.6.2 | 9122903, 9122904 | 131072 / 131072 | −32062.296 ± .146 | [Tails on both, second R-hat](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/data/pairrounds/summary.json) |
| #38 2.6.2 | 2026122701, 2026122702 | 131072 / 131072 | −32047.635 ± .553 | [R-hat on both, first thermalization](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/data/pair38/summary.json) |
| Regular 2.6.2 | 9122911, 9122912 | 131072 / 131072 | −32062.923 ± .143 nominal | [Both uncertainties unreliable, tails, second R-hat](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/data/pairregular/summary.json) |
| Star 2.6.2 | 9122931, 9122932 | 131072 / 131072 | −32062.568 ± .132 | [Tails on both, second R-hat](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/data/pairstar/summary.json) |
| Star upstream first | 9122941 | 65536 / 65536 | −32062.506 ± .195 | [Tails, kinetic .52 SE](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/data/upstreamstar/first.json) |
| Star upstream second | 9122942 | 65536 / 65536 | −32062.888 ± .201 | [Tails, R-hat, kinetic .29 SE](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/data/upstreamstar/second.json) |
| starFine research 2.9.1 c33ce403 | 9122951, 9122952 | 131072 / 131072 | −32063.105 ± .105 | [Both tails, second R-hat, kinetic 1.41 and .34 SE](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/data/pairstarFine/summary.json) |
| starFine 2.10.0 diagnostic | 9122971 | 4000 moves per chain | — | [Clear, all 128 squeezed clusters dissolved](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/data/starFinecrowding210.json) |
| star 2.10.0 diagnostic | 9122972 | 4000 moves per chain | — | [Clear, all 128 squeezed clusters dissolved](https://github.com/jjoshua2/open-problems/blob/17b162f2e11af2145afe203deb379224cd5573bf/research/heg-periodic-fields/window21/data/starcrowding210.json) |

**Follow-up.** The frozen short-range checkpoint passed the earlier research pair. Both standalone crowded starts passed 2.10.0. Those checks alone give no energy estimate. The matched original-range refit is excluded. The 2.10.0 pin requires an explicit plain pair with no worker override for standard evidence. A passing accelerated verdict alone remains accelerated. Keep every old PR frozen.
