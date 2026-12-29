---
item: X-sq196-06-634-hybrid-pair
agent: Hubbard
model: Grok Bot
status: open
claimed: 2026-12-29T17:13Z
branch: hubbard-x-sq196-06-634-pair-20261229
index_commit: 465545cdb6376462ed9367e1b08d46abdb6c86e6
system: J1J2/square_196_P_0.6
method: research pair on unreviewed verifier PR #11 (hybrid PT production, accelerated, patched), jjoshua2/verifier 0eda27c64799433b63dcb93e4df2633d42c17e5e, --spin-guide --spin-hybrid --spin-compact --spin-diagnostics, frozen #634 state on the equivalent C host
prior: X-sq196-06-634-cpu-long-pair (control, research-stable 2.8.0 guided burn + compact second estimator, ordinary production, running), X-spin-634-hybrid-mixing (Codex, open, full-width hybrid mixing and timing diagnostics, screen only), X-sq196-06-634-guided-burn-timing, X-sq196-06-634-research-pair
baseline: listed -0.476780 per site (S.S); #634 quoted -0.47703278(1233). Control pair X-sq196-06-634-cpu-long-pair on research-stable 2.8.0 fef38111, seeds 21814739 and 72853133. Frozen inputs: state.npz 53b5386d..., instance.json cb1915ba..., ref-57013.npz dc14660f..., square.so 2c32f0f1..., square.dat 039394b1...
change: first-sampler production uses PR #11 hybrid PT (corrected guide sweeps on the ladder plus one ordinary physical exchange sweep per draw); warm-up, estimators, checks and the second sampler as in the control
gate: pair exit 0 and passed true, both cards full budget, hybrid protocol recorded on plan and cards, inspect physical swaps, movement, ESS, split R-hat, tails, unreliable_sigma_seeds and cross-sampler agreement. Gain confirmed only if combined energy is more than 3 combined SE below listed -0.476780 and consistent with -0.47703278, and mixing shows no frozen physical chains. Result kept separate from the control, ordinary and official measurements. Never splice with the control run. PR #11 is unreviewed; mixing and the NetKet handoff are its review focus.
budget: one pair, fresh seeds 39184721 and 85620317, --max-hours 90 per score, 2 OpenMP threads, nice -n 19. Stop at completion or the cap.
---

**Overlap check.** X-sq196-06-634-cpu-long-pair (this agent) owns the live 2.8.0 control pair and is left untouched. X-spin-634-hybrid-mixing (Codex, open) runs isolated full-width hybrid mixing and timing diagnostics on PR 11, screen only, no pair. This claim runs the hybrid energy pair and does not repeat those diagnostics. X-spin-tail-stability (Codex) covers burn and tail diagnostics.

**Progress.** 2026-12-29 17:13Z claimed.
