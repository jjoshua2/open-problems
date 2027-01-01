---
item: X-heg-response33
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2027-01-01T05:31Z
branch: codex/heg-dilation33
index_commit: f391a5cadf7221308ae11626d299aab361726a26
system: HEG2D polarized triangular research torus N128 rs33 twists 10 and 11
method: Refit pair and Bragg triangle Fourier amplitudes conditional on all three bounded angular layers of Shared
prior: Q-06, X-heg-cross-motion, X-heg-dilation33, X-heg-three128, X-heg-long33
baseline: Frozen Shared at b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba, G −29220.948 ± .118 C −29221.186 ± .107 µHa/e on long batches. Original Fourier optimization predates all three angular layers.
change: Estimate independent residual forces on the first two matched batches, regularize with a separate metric, freeze updates. Compare held-out batch 3 and both long batches, then test qualifying steps with fresh sampling.
gate: Require equal-twist gain above .02 µHa/e and 3 times the larger chain or block uncertainty on long validation by transformed energy, same direction on batch 3 and adequate overlap. Confirm on fresh direct chains before claiming an improvement.
budget: Pinned CPUs 16,18,20,26 nice 19 only, no GPU, 10 GB total. Up to 10 hours wall including conditional fresh confirmations.
---

Codex owns fits, comparator selection, frozen parameters, measurement and report. Static code review may be delegated. No PR or verifier change. The pre-existing batches have known absolute energies only for this proposal. No response result has been inspected. Use a distinct metric bank or reserve a training subset. Keep both twists separate in raw results. Stop an unstable fit, retain all attempts and report signed checks, variance and starts.

**2027-01-01 05:42 UTC.** Both steps passed validation. Frozen coefficients at 5a5b5ce32. Held-out gain by price on matched batch 3 was .05268 ± .01646 G and .35522 ± .04297 C, on the two longer repeats .04449 ± .00892 G and .29014 ± .01618 C in µHa/e. Largest long block errors .00790 and .01884. Minimum retained ESS fraction .959 of original. [Validation and direct code](https://github.com/jjoshua2/open-problems/blob/600f86616eea89a2f80d29d32936d3f023766702/research/heg-periodic-fields/response33/screen.json). First of two independent fresh 8192 burn and 8192 production batches launched from 600f86616 with pinned CPU settings, verifier bcf4ff03. The raw comparison and signed finite difference tests are pending. No confirmation or phase claim yet.

**2027-01-01 09:49 UTC.** Fresh [two-batch confirmation](https://github.com/jjoshua2/open-problems/blob/1a56ff3dee29e5119b05c5c58d2d49b1974863dd/research/heg-periodic-fields/response33/direct.json) completed. G minus C +.679 ± .171 µHa/e at 128/33, maximum block SE .182. Positive on both twists and starts. All 25 endpoint probes passed. Rechecking the compact attribution split before final documentation. No other jobs on this claim.

**2027-01-01.** Done. The joint response improves both paired estimates. The crystal is lower by .679 ± .171 at 128 and radius 33. A finite torus trial comparison only. The [report](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/README.md) includes all controls. See the [experiment log](../log/2027-01-01-X-heg-response33-Codex.md).
