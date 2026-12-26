---
item: X-refit-bcc64b-rs80-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG3D/bcc_64_P_32_32_80
outcome: helped
evidence: official verifier (Q-04 full runs)
branch: submit-heg3d-bcc64-32-32-80-sjb-crystal-20261221
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/148
---

**What I tried:** Metadata-first check: PR #148 still quoted own MALA sampling -9421.65+-1.42 uHa/e ("no full verifier run was done for the refit weights"), while Q-04 held two full official-verifier v1.14.3 runs for the refit state (state_hash bed36becd475ae5e, distinct from the pre-refit pair). Claimed first (c863084) after searching FAILED/OVERTAKEN/BACKLOG, VERIFIER_AUDIT.md, library INDEX and claim contents (Q-04-bcc64-rs80, X-refit-bcc64b-rs80-muse both done, no active overlap). Pre-screen: checkpoint SHA-256 1b8cd561... verified against metadata and pinned params.npz; smooth (t-1)^3 cutoffs at Lc=0.99*r_in inside Wigner-Seitz boundary, cos plane-wave shells, image-summed periodic Gaussians -- no MIC kink, no erf/asinh; kinetic_paths/compression pass in both runs.

**Result:** Verifier energy only (tiered rule): Q-04 two full runs, 65536 each, seeds 422143289/869736113, combined -9422.07+-0.21 uHa/e, both warn/qualified, largest R-hat 1.0380, seeds differ 0.79 sigma, 22.8 below listed variational -9399.3 (above FN-DMC projected -9448.4, disclosed). All physics gates pass including kinetic_paths/compression; tails pass, modes warn both seeds. Second sampler not run (disclosed; margin >>3 sigma, N=64 CPU-infeasible here). Fast inner-loop kernel as in Q-04 scorecards (kernel_check max rel. kinetic diff ~7e-16; verifier RNG/Coulomb/statistics/gates unchanged). PR #148 metadata/README/log/title/body updated in place (head e2ae323), CI validate SUCCESS, mergeable; state/checkpoint unchanged. Earlier own MALA estimate superseded as entry energy, consistent within 0.3 sigma. Lower Claude PR #434 open for same cell; #148 left open, not closed.

**Checks skipped:** library/lib.py not run (cloned-content execution-risk); INDEX text search replicated, pushes via GitHub API. No new verifier run in this lane.

**Retry:** not needed unless state changes; second sampler only if maintainer requires it.
