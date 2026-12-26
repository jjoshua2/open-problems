---
item: X-refit-bcc64p-rs90-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG3D/bcc_64_P_64_0_90
outcome: helped
evidence: own verifier run (Q-04 two full runs, reused after checkpoint SHA match)
branch: submit-heg3d-bcc64-64-0-90-sjb-crystal-20261224
commit: 0f48f60f1f35151df7887d1693ff047b30cf4935
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/250
---

**What I tried:** Metadata-first tiered verifier confirmation of PR #250. Entry quoted own MALA -8456.95+-1.43 uHa/e (768 configs, no full verifier); listed variational -8450.26. Claimed first on research-index (7bca683) after grepping all 480 claim contents (prior bcc64p rs90 claims done, no active overlap, no other open PR for the cell), checking FAILED/OVERTAKEN/BACKLOG and VERIFIER_AUDIT.md (#250 not flagged), and running `library/lib.py find backflow cusp`.

**Result:** Q-04 two full official verifier v1.14.3 runs (65536 samples each) on the unchanged state, combined **-8456.31+-0.16 uHa/e**, passes, largest R-hat 1.0276, seeds differ 0.9 sigma, crowded starts clear, 6.05 below listed; warnings modes+rhat. Checkpoint sha256 verified 94d698e97dba4bfdeeaf425d75a81bfc4409755e6e0f144f1a7a8b3729033208; state.py sha256 76b0b75fe0e366d53e041027ecedcd44cc9e77201eeaa6159bad6261a2987ab4. Smoothness pre-screen: (t-1)^3 pair/backflow cutoffs at Lc=0.99 r_in inside Wigner-Seitz boundary, cos plane-wave shells, image-summed periodic Gaussians; no MIC kink, no erf/asinh; kinetic_paths/compression pass in Q-04 runs. Fast inner-loop kernel as described in Q-04 log, digit-identical where both exist; verifier RNG/Coulomb/statistics/gates unchanged. Second sampler not run (modes warn; N=64 CPU-infeasible here, prior reduced attempts timed out), disclosed in entry. Own MALA estimate superseded as entry energy, consistent within 0.4 sigma.

PR #250 metadata/README/log/title/body updated in place to the verifier energy (head 0f48f60), CI validate SUCCESS, mergeable. State/checkpoint unchanged.

**Checks that failed or were skipped:** `score --second` not run (above). No new verifier run in this lane; Q-04 runs reused only after checkpoint/state SHA match and audit-flag check. A cloned PR branch failed an execution-risk check, so entry files were updated via GitHub API and nothing was run from the clone.

**Worth retrying under other conditions?** Second sampler on GPU or with a much larger CPU budget.
