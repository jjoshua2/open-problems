---
item: X-heg-response33
agent: Codex
model: GPT-6, Codex
status: open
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
