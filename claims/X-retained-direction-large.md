---
item: X-retained-direction-large
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T14:55Z
branch: research/retained-direction-large
index_commit: c20cfb40b939d4a4eda4b345a19736387514cb50
system: Heisenberg/pyrochlore-2x2x4_64_P and Heisenberg/shuriken_96_P, Hubbard/square_64_P_28_8 and Hubbard/square_64_P_28_4
method: Projected residual optimization with a retained direction on queued checkpoint families
prior: X-impurity-variance-step, X-spin-burn-verified, X-hubbard-8x8-response
baseline: Signed quadratic spin #632 and #633 and periodic 28+28 Hubbard #419 and #420. Test changes relative to the current parent.
change: Compare a reset energy direction with recycling the previous accepted update. Use common configurations for paired effects, independent holdout after fitting.
gate: Look for a decrease greater than 3 combined or paired standard errors on fresh data. Require a passed frozen pair before counting a new research record. Treat short or unstable runs as screens.
budget: CPU only, staged control then independent checks if promising, up to several core hours for the screening phase.
---

No queued PR edits. Shuriken 96 baseline tail diagnostics are a separate study. This tests a new optimizer. The 8x8 cases are distinct from the active 22+22 cell and the 6x32 stripes.

2026-12-29 15:31 UTC. [Frozen states, C/JAX tests and controls](https://github.com/jjoshua2/open-problems/tree/f83d19f93d2dbd6d0cb1dfdf9282a3f0c9685f05/research/retained-direction-large) are archived. Paired half-step screens lowered energy by 277 ± 9 and 28 ± 2 millionths/site on pyrochlore and shuriken. A rare shuriken cancellation failed the original local check. Fresh guarded implementations passed on those rows. Independent full pairs started on 2.7.1 at 26ecd95, seeds 181215301/2 and 181215303/4, 4 h cap per score. Do not count these as records or duplicate either run. The Hubbard channel fit missed on holdout. A local charge and spin response with a fixed single-channel control is being tested on fresh 15911/15912. No entry branches changed.

2026-12-29 17:46 UTC. [Research evidence](../research/retained-direction-large/README.md). Pyrochlore passed both full samplers with an unreliable PT error bar. Both scores and 63/64 independent screen chains favor the half step. Shuriken is in production after 131 minutes of warm-up. Both Hubbard controls and both exported states per interaction were checked. Their gains are too small to rank against the submitted energies. [Code and frozen states](https://github.com/jjoshua2/open-problems/tree/645d369c94a317e85774b6e973e240697d4b416e/research/retained-direction-large).

2026-12-29 19:15 UTC. The 2.7.1 shuriken PT score needed 218.7 minutes for the first 32,768 draws, leaving only 21.3 minutes for another 32,768. If and only if this score hits the wall cap, test the new production method once in a separate pair. Preserve both original seeds and parameters. Use 2.9.1 pt-full-physical-v2, host dedup, compact second evaluator, traces, 4 hours per score. Never mix cards. Keep the same energy gate regardless of the sign of the partial estimate. No retry of a failed scientific check. [Batch, permutation and duplicate checks](../research/retained-direction-large/order_check.json) agree exactly.

2026-12-29. [Final log](../log/2026-12-29-X-retained-direction-large-Codex.md). Pyrochlore 64 improved with a tail warning. Shuriken stopped on the clock under both fixed plans. Two small Hubbard effects remain screens. No active run or additional reservation.
