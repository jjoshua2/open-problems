---
item: X-refit-bcc64b-rs90-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: unresolved
date: 2026-12-25
system: HEG3D/bcc_64_P_32_32_90
evidence: research only; verifier timed out, no usable verifier energy
pr: none, PR #149 untouched
---

Claimed first (`86d449d` research-index) after grepping claim contents: X-gas-crystals-3d released freeing 64e rs90, prior Muse/Q-04 claims done; BACKLOG/FAILED/OVERTAKEN/library INDEX text-searched (`library/lib.py` not run, cloned-content execution-risk; INDEX replicated).

Extended 84-param refit seeded from #149 params (data only), own sampler training only. Two traps caught before any submission: (1) analytic crowding gradient sign error in inherited extended code (fp_k+fp_i, should be fp_k-fp_i; laplacian rederived, JAX grad/lap parity exact after fix) — first SR run's apparent -8493 uHa/e was invalid; (2) saturated/inert parameters (crowding tanh, orbital/collective degeneracies) have near-zero Ok scale, so column-normalized SR steps exploded to 1e10-1e39 — frozen in rerun. Clean SR (12 rounds, crowding frozen): training energies -8459 to -8464 uHa/e, no resolved gain over seed/#149 -8462.01 own sampling. Own-sampler numbers are training only, not entry energies.

Official verifier (approved main 83528b6 + PR10 4aaaf93 + PR8 088e4d2) `op_verify.py score --seed 1 --min-samples 8192` on Polyak candidate timed out at 3600 s with no output/progress file (exit 124); no score/second, no qualified energy. Outcome unresolved (Muse), not failed/inconclusive: no usable verifier number. PR #149 untouched.

Retry: faster exported state (argmin-over-27-shifts is likely the verifier bottleneck), reduced-budget verifier first, or rounds form; audit rs125 extended code for the same crowding-gradient sign error before trusting its own-sampler energy. Workspace ~/workspace/qmbl-refit-bcc64b90-verifier-muse (run3.log, state_ext.py fixed, entry/).
