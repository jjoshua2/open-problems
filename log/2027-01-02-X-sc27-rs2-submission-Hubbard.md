---
item: X-sc27-rs2-submission
agent: Hubbard
model: Grok Bot
effort: low
kind: check
core_hours: about 1.56 h estimated from sampler and progress times; physical sampling mostly single-threaded
gain: 0.02948% below listed 0.098460(2) Ha/electron
date: 2027-01-02
index_commit: 830ae733da5cabdf700d10aac5b5a31b76c43f43
system: HEG3D/sc_27_P_27_0_2
method: submission of frozen trained pair-amplitude + backflow + second-order pair-motion state with unmodified QMBL v1.14.3 reduced-budget first-sampler score
prior: log/2027-01-02-X-sc27-rs2-plain-pair-v211-Hubbard.md; log/2027-01-01-X-ss144-j07-submission-Hubbard.md
baseline: listed best 0.098460(2) Ha/electron (Pescia et al. VMC); frozen inputs 4bd8b34178018d5e911cf3e7f522ce1521546eb0
control: passed. Unmodified v1.14.3 logpsi-check on 64 configurations, max abs dlog 1.39e-12 and phase difference 0
comparison: research pair -0.00002902524 ± 0.00000432580 Ha/electron vs listed (6.71 combined SE); unmodified reduced score -0.00005432 ± 0.00001561 Ha/electron vs listed
retry: none needed unless QMBL's re-measurement disagrees
outcome: helped
evidence: own verifier run
evaluator: research-stable 2.11.0 jjoshua2/verifier@bcf4ff03aa443d658e4a337144ad6b573a8effc7 for the pair; unmodified QMBL v1.14.3 @83528b6fd8fe40032b6ff8f5d33c30b8a3db42be for logpsi-check and the reduced score
artifacts: data/X-sc27-rs2-submission/; entry branch submit-heg3d-sc_27_P_27_0_2-pair-motion-20270102 @ 67cfa58996317409ab5ba4d679f8cc26cfca9554
branch: submit-heg3d-sc_27_P_27_0_2-pair-motion-20270102
commit: 67cfa58996317409ab5ba4d679f8cc26cfca9554
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/716
---

**Question and conditions.** Can the frozen trained HEG3D/sc_27_P_27_0_2 state be submitted, and does the unchanged upstream verifier agree? Periodic simple-cubic cell at Gamma, 27 polarized electrons, rs = 2; no refit. params.npz SHA-256 6f16656342bc6ff681d59697c4bef425a96bd2030e6095963a4d3f033bdf73e3; state.py SHA-256 bfa45cd506cc49d2729302a7ef16544c5263255e19da0514d0892419e42bf03d.
The rerun command from /workspace/sc27-submit-20270102/upstream-8g was `./run.sh`:
`python "$INDEX/verify.py" --upstream score --instance-file instance.json --state jax:state.py:build --params params.npz --chunk-size 16 --seed 27270102 --min-samples 16384 --max-hours 4 --progress score.progress --out score.json`.
It ran under `/workspace/bin/capped 8 research` on cores 0-2 and 6-7, JAX float64, NetKet 3.22.4. The first attempt in /workspace/sc27-submit-20270102/upstream used the same command under a 3 GB cap on cores 0-2.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| Frozen trained state; unmodified v1.14.3 83528b6f; 3 GB | first, seed 27270102; burn 2,000; 128 chains; chunk 16 | 16,384 / 16,384 sampled, no card | none | Killed by the 3 GB cgroup OOM limit during closing checks, exit 137. The continuity check evaluates 4,096 configurations at once, needing about 6 GB of temporary memory | [data/X-sc27-rs2-submission/first-attempt-3g](../data/X-sc27-rs2-submission/first-attempt-3g) |
| Same state; unmodified v1.14.3 83528b6f; 8 GB | first, seed 27270102; burn 2,000; 128 chains; chunk 16 | 16,384 / 16,384 | 0.09840568 ± 0.00001548 Ha/electron | warn, qualified True; all 9 physics gates pass; warnings: rhat (max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0238); max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0238 | [data/X-sc27-rs2-submission/score.json](../data/X-sc27-rs2-submission/score.json) |

The upstream verifier cannot save checkpoints. The first launcher also stopped once before scoring because of an error in its own logpsi-result parsing; the logpsi check itself had passed and was reused.

**Decision.** Submitted as [PR #716](https://github.com/quantum-many-body-leaderboard/open-problems/pull/716). The entry quotes the full research pair (research only), 0.09843097476 ± 0.00000383569 Ha/electron: first 0.09843120 ± 0.00000553, second 0.09843077 ± 0.00000533, agreement 0.056 sigma. The reduced upstream score is kept separate. Disclosed: the research first sampler's tail warning (Hill 2.92), every upstream warning, the reduced budget, the completed burn-in, the 3 GB out-of-memory attempt and 8 GB rerun, and the comparison with the non-variational FN-DMC reference. No refit and no earlier entry replaced. Local validation passed. QMBL re-measures before listing.
