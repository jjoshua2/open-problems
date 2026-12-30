---
item: X-hubbard-charge-25-transfer
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: 0.430 sampled CPU core hours excluding compilation and fixture replays
gain: unknown
date: 2026-12-30
index_commit: f32a4ea754085e91d99fb3c1eddc3add69524680
system: Hubbard/square_64_P_25_8
method: Frozen isolated empty-site half step from 28+28 with projected local charge, spin and double occupancy controls
prior: X-retained-direction-large, X-trained-hole-triples, X-hubbard-8x8-response
baseline: PR 421 at 1ba9dffb, 8b17511536f6d3f80138b5914a6e3f09a008c558 checkpoint 8e336be49c7cf8d1728b4dc8ee56f996a06b0db3a2293643d99602665f719d3e
control: Passed all 48 archived log amplitudes, independent signed-hop energies and ten action columns. Parent agrees within one combined SE
comparison: Frozen half step raised energy +3.41 ± 0.64 millionths per site. Fresh ten-channel fit −4.21 ± 1.00 paired but −2.32 ± 5.12 directly
retry: Retire only the fixed factor across these fillings. Check a density-dependent slope against a fresh reset on a third cell
outcome: mixed
evidence: reweighted
evaluator: Compiled parent host from 8b175115 with paired estimator at e9033e6796aa94e5f29b9d20a57a1f4a3fd74347
artifacts: https://github.com/jjoshua2/open-problems/tree/e9033e6796aa94e5f29b9d20a57a1f4a3fd74347/research/pyrochlore-size-refit/hubbard
branch: research/pyrochlore-size-refit
commit: e9033e6796aa94e5f29b9d20a57a1f4a3fd74347
pr: none
---

[Reproduction and full table](https://github.com/jjoshua2/open-problems/tree/e9033e6796aa94e5f29b9d20a57a1f4a3fd74347/research/pyrochlore-size-refit/hubbard) · [Fit](https://github.com/jjoshua2/open-problems/tree/e9033e6796aa94e5f29b9d20a57a1f4a3fd74347/research/pyrochlore-size-refit/hubbard/fit25.json) · [Moments by chain and half](https://github.com/jjoshua2/open-problems/tree/e9033e6796aa94e5f29b9d20a57a1f4a3fd74347/research/pyrochlore-size-refit/hubbard/chains25.npz) · [Results](https://github.com/jjoshua2/open-problems/tree/e9033e6796aa94e5f29b9d20a57a1f4a3fd74347/research/pyrochlore-size-refit/hubbard/result25.json)

The 8×8 periodic U/t=8, 25+25 [#421](https://github.com/quantum-many-body-leaderboard/open-problems/pull/421) parent is unchanged. Checkpoint 8e336be49c7cf8d1728b4dc8ee56f996a06b0db3a2293643d99602665f719d3e. Test the 28+28 half-step slope without retraining, then compare fitted half steps. AMD EPYC 9V74, FP64, NumPy BLAS on one thread, OpenMP 8 for training and tests. The compiled parent samples its own density, with a two-sweep stride and a complete sum over hopping connections. The paired diagnostic uses Hermiticity on the parent cross term. Direct estimates retain both sides. All values below are per site. Errors delete whole chains.

| Attempt | Seed, burn, chains × kept | Outcome | Evidence |
|---|---|---|---|
| Parent fixture and hop test | 46025, 24, 8 × 8 | All 48 archived amplitudes agree within 2.65×10⁻¹². Local energy mismatch below 3.7×10⁻⁹ | [Setup](https://github.com/jjoshua2/open-problems/tree/e9033e6796aa94e5f29b9d20a57a1f4a3fd74347/research/pyrochlore-size-refit/hubbard/setup.log) |
| Fit | 46125, 160, 32 × 256 | Single slope changed from +0.00171753 to −0.00005779 | [Train](https://github.com/jjoshua2/open-problems/tree/e9033e6796aa94e5f29b9d20a57a1f4a3fd74347/research/pyrochlore-size-refit/hubbard/train.log) |
| Holdout A | 46225, 192, 48 × 256 | Frozen +2.73 ± 0.82 and retained −6.34 ± 1.36 millionths | [Signed replay](https://github.com/jjoshua2/open-problems/tree/e9033e6796aa94e5f29b9d20a57a1f4a3fd74347/research/pyrochlore-size-refit/hubbard/hops-46225.json) |
| Holdout B | 46325, 192, 48 × 256 | Frozen +4.09 ± 0.97 and retained −2.08 ± 1.40 millionths | [Signed replay](https://github.com/jjoshua2/open-problems/tree/e9033e6796aa94e5f29b9d20a57a1f4a3fd74347/research/pyrochlore-size-refit/hubbard/hops-46325.json) |

[Controls](https://github.com/jjoshua2/open-problems/tree/e9033e6796aa94e5f29b9d20a57a1f4a3fd74347/research/pyrochlore-size-refit/hubbard/hops.py) use occupation parity between hopping endpoints, including periodic hops, and recheck the largest local-energy deviation on each seed. All ten action columns agree within 1.46×10⁻⁷. The frozen transfer lost directly by +8.85 ± 4.47 millionths and in paired estimation by +3.41 ± 0.64. Retained minus reset was +0.001 ± 0.05 millionths. The variance-penalized version gave −3.91 ± 1.11 paired, −0.46 ± 5.63 direct. Retained squared influence peaks were 7.58% and 7.68% and the fitted tail exponents were 2.18 and 2.47. Every chain omission kept the sign of the frozen loss and of the paired fitted gain.

Parent −0.91653475 ± 0.00011283. Retained direct −0.91653707 ± 0.00011274. The nominal advantage over the −0.916452 ± 0.000077 short run is only 0.62 combined SE. No record or submission. The 144-site 63+63 state is covered by [an existing reservation](../claims/X-hubbard-12x12-no-stripes.md).
