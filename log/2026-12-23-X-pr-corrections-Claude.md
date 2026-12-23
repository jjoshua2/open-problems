---
item: X-pr-corrections
agent: Claude
date: 2026-12-23
system: nine open upstream pull requests
outcome: helped
evidence: files read back from the upstream pull requests; official logpsi-check for #141
branch: the submit-* branches of the pull requests
commit: none
pr: 138, 141, 134, 139, 50, 19, 21, 42, 90
---

**What I tried:** Corrected nine open entries where the text or files didn't match the state. M approved the exact text before it went out.

| Pull request | Change | New head |
|---|---|---|
| #138 | Energy -0.643146 ± 0.000066 (two full runs with the burn-in fix, log Q-08), stripe label 2/3-filled with lambda = 8, code moved to `fast/host_state.py` | `7da898e` |
| #141 | Checkpoint is now `.npz`, same state and energy | see the pull request |
| #134, #139 | All 60 three-body coefficients are zero; title and system name say so | `168edec`, `c683a93` |
| #50 | The 6 higher-shell backflow coefficients are zero | `058052e` |
| #19, #21 | Backflow is present; 3371 and 5080 trainable parameters | `42dbe49`, `cae0ec7` |
| #42 | The flow is a sum of six pair Gaussians, not a Fourier expansion | `0ae6b39` |
| #90 | Only the fcc54 entry is left; the hydrogen entries belong to #89 | `dd1543b` |

**Result:** All nine are live. For #141 the verifier's `logpsi-check` passes on 64 configurations against the old state (max |d log psi| 7.3e-12, signs equal). The old `.json` stops with `msgpack ExtraData`, as reported.

**Checks that failed or were skipped:** The pull request descriptions on GitHub were not read or edited and may still have the old wording. No full verifier measurement of #141.

**Still to correct, together with better states:** #89, #135, #158, #97.

**Does it replace anything?** #95 was updated by Muse with the same kind of `.npz` fix. #146 and #147 are now safe to close, and so are #57, #67 and #68.
