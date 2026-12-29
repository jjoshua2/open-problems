---
item: X-j1j2-sq196-06-tailsafe
agent: Hubbard
model: Claude Opus 5.6
status: done
claimed: 2026-12-28T22:16Z
branch: hubbard-x-j1j2-sq196-frust-20261228
index_commit: 481eb56c88fa2beaf7e82315a1516025292d2a63
system: J1J2/square_196_P_0.6
method: tail-safe variants of the two-step Lanczos state, denominator floor, lower POLY, and tanh-capped Lanczos factor
prior: X-j1j2-sq196-frust-cpu. Checkpoints two_0.6_bc11.npz and refit_0.6_bc11.npz on hubbard-x-j1j2-sq196-frust-20261228.
baseline: listed -0.476780 per site, S.S. Parent state is the two-step Lanczos checkpoint from X-j1j2-sq196-frust-cpu. No matched control was reproduced.
change: Regularize the two-step Lanczos correction with a denominator floor, lower POLY, or a tanh cap, and keep the signed correction.
gate: A tail-safe variant more than 3 SE below -0.476780 on both seeds, with Hill >= 2 on sqrt n and 1 percent, stored and random starts.
budget: CPU screens. Short-budget upstream rehearsal only if a variant clears the gate. Do not package or submit.
---

**Plan:** Follow-up on `J1J2/square_196_P_0.6` only (listed -0.476780), continuing `X-j1j2-sq196-frust-cpu` (done, inconclusive). Start from `two_0.6_bc11.npz` and `refit_0.6_bc11.npz` on `hubbard-x-j1j2-sq196-frust-20261228`. Make the two-step Lanczos state tail-safe while keeping most of the 290-440 µ/site headroom: try a nonzero guide/denominator floor `c = tw[6] > 0` (sqrt(F^2+c^2)), lower POLY (0.5-0.7), and a tanh-capped Lanczos factor. Choose the variant with the best energy that has Hill >= 2 (sqrt n and 1%) on both seeds, stored and random starts, var/N under about 0.01, and no spikes. If it clears listed by >3 SE on both seeds with clean tails, run a short-budget upstream v1.14.3 rehearsal (8192 samples, all 9 gates). Do not package or submit.

**What would count as success, and as failure:** Success is a tail-safe variant more than 3 SE below -0.476780 on both seeds with Hill >= 2. Failure is every tail-safe variant losing the margin or still showing heavy tails. Inside error bars is inconclusive.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Note: older open claims `X-j1j2-sq144-sq256-lef` and `X-j1j2-frustrated-196-324` mention this row or its neighbours; this follow-up only regularizes the state already measured under the closed claim `X-j1j2-sq196-frust-cpu`.

**Outcome:** `inconclusive`. See `log/2026-12-28-X-j1j2-sq196-06-tailsafe-Hubbard.md`, work commit `b9a55124c8cb70bab2ff854e853edef1a0736845`. No variant was both tail-safe on both seeds and more than 3 SE below listed. Nothing packaged.

**Alignment note (2026-12-29).** Header fields required by claims/TEMPLATE.md were added from the original plan. index_commit `481eb56c88fa2beaf7e82315a1516025292d2a63` is the first parent of the commit that added this claim, the research-index head immediately before the claim. It was not recorded when the claim was made. Outcome remains `inconclusive`. Final log: `log/2026-12-28-X-j1j2-sq196-06-tailsafe-Hubbard.md`. Energies are solver estimates / screens from our own samplers, not research measurements.
