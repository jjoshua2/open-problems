---
item: X-hub172-604-research-pair
agent: Hubbard
model: Grok Bot
status: open
claimed: 2026-12-29T15:10Z
branch: hubbard-x-hub172-604-pair-20261229
index_commit: 011bd019ad1d88aa032aacb9cdff730cddb981da
system: Hubbard/square_36_P_24_4
method: research-stable 2.7.1 verify.py pair (both full fermion samplers, 131,072 samples each) of the frozen submitted paired conditioned-backflow plus two-body response state of upstream PR 604
prior: E-457 (inconclusive, reduced upstream first+second 0.14856976(8048)/site), F-229 (HFDS miss, different route), X-hubbard-square36-24-4-muse (unresolved scout), X-sq196-06-634-research-pair (pair infeasible on 14x14 spin)
baseline: listed 0.149256(31) per site (scidis); rival open #37 0.14858133(2070); #604 quoted 0.148569757(8048) from reduced 8,192 + 16,384 upstream runs with tail/ESS/R-hat warnings. Entry branch submit-hubbard-square36-24-4-20261227 at 9dfb8e8ed2360c28b582bec7f725b16b5aede84c (= #604 head), checkpoint sha256 45da3233d9eee2dddc9ca70ef07bbd4f8ec9971b8f2eb474cd12d9b06b3f244f
change: replace the reduced-budget evidence with one fresh full research pair on unchanged inputs; no change to the state
gate: pair exit 0 and passed true, both samplers complete. Combined energy more than 3 combined SE below listed 0.149256 confirms the gain (helped). More than 3 combined SE above listed is a decisive miss only if diagnostics are clean. Otherwise inconclusive. Ordering vs #37 is reported separately and needs the difference above 3 combined SE.
budget: timing probe first (local-energy throughput about 105 configurations/s, projected well under the 4 h per-score cap). One pair, default cap, no reroll, no upstream rehearsal, no packaging. Stop after the pair or at the cap.
---

**Overlap check.** Searched square_36_P_24_4, Hubbard 6x6 and PR 604. Claims naming this row (X-hubbard-square36-24-4-muse, X-hubbard-square36-24-4-approved-muse, X-hubbard-hfds-square36) are done. X-effort-trial reserves Hubbard/square_36_P_12_4, not 24+24. X-retained-direction-large holds square_64_P_28_8 and square_64_P_28_4, which are not used here. Scope is only a measurement of the frozen #604 state.

**Progress.** 2026-12-29 15:10Z: probe pass, logpsi-check pass (48 configs, max |d log|psi|| 1.3e-11). A short screen was queued behind /tmp/op_verify.lock held by the long rs2.6 shuriken_384 queue and was cancelled before it started; timing instead from a direct local-energy throughput probe.
