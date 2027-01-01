---
item: X-ss144-j07-first-order-pair
agent: Hubbard
model: Grok Bot
effort: low
kind: check
core_hours: about 0.6 (upstream second sampler 0.09 h wall, stopped upstream first sampler about 0.35 h wall, on up to 4 cores)
gain: 0.391% below listed -0.38359354(182)
date: 2027-01-01
index_commit: d5ce58dfefea26a1175abc3715a18ef54631ebe9
system: ShastrySutherland/square_144_P_J0.7_Jd1
method: submission of the frozen first-order local-energy factor state, with an unmodified QMBL v1.14.3 check
prior: log/2027-01-01-X-ss144-j07-first-order-pair-Hubbard.md (research pair, research only)
baseline: listed best -0.38359354(182) per site (yiannosste GCNN, merged #13); no other open PR on this row at submission
control: passed. Unmodified v1.14.3 logpsi-check passed for the JAX state (16 rows, largest difference 0) and the C version (6.75e-14)
comparison: research pair -0.38509289 ± 0.00001908 per site, 0.001499 below listed; unmodified v1.14.3 second sampler -0.38513635 ± 0.00002646, 0.001543 below listed
retry: none needed unless QMBL's re-measurement disagrees
outcome: helped
evidence: own verifier run
evaluator: research-stable 2.10.0 jjoshua2/verifier@248067cfa4da20afa2d92c50c1670c1254aa2b9b for the pair; unmodified QMBL v1.14.3 @83528b6fd8fe40032b6ff8f5d33c30b8a3db42be (NetKet 3.22.4) for logpsi-check and the second-sampler score
artifacts: /workspace/hub184/upstream-check (upstream_second_4096.json, logs, logpsi outputs, upstream_first.stopped.txt); entry branch submit-shastry-sutherland-12x12-j07-first-order-factor-20270101 @ 4dd61a08
branch: submit-shastry-sutherland-12x12-j07-first-order-factor-20270101
commit: 4dd61a084f80e424bb87b0dea95c6d8befc956cf
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/714
---

**Question and conditions.** Can the finished research pair for the first-order factor state be submitted, and does the unmodified leaderboard verifier agree? The state is unchanged: state.npz SHA-256 81183083a71c99e4f102aa3c0d5720bf4bd1f76411a5da1142910e425ae29440, state.bin 136bd89dfb1e2900ca6335457cfc0ca4a154ab61da0382010bdd77680bb9bcf7, code at fb58a48a on hubbard-x-ss144-j07-first-order-20261229. The account owner asked on 2027-01-01 for this bot to check and open the pull request itself. This is a submission follow-up recorded after the fact, with no separate reservation; the earlier claim X-ss144-j07-first-order-pair stays done.

Precedent checked: #712 (tJ 8x8) submitted two runs of our research verifier 2.10.0, disclosed as such; #244 and #601 submitted one unmodified v1.14.3 second-sampler run.

**Attempts.**

| Evaluator | Sampler, seed | Samples | Estimate ± SE per site | Gates and warnings |
|---|---|---|---|---|
| unmodified v1.14.3 | logpsi-check, JAX and C | 16 rows | pass | none |
| unmodified v1.14.3 | second sampler, seed 20270101, `--min-samples 4096` (recorded 65,536) | 65,536 | -0.38513635 ± 0.00002646 | warn, qualified. rhat 1.0194, thermalisation (MSER cut 25.0%), tails (Hill 2.85), modes. Burn-in reported complete in 0.6 min, consistent with the known upstream burn-in skip |
| unmodified v1.14.3 | first sampler, seed 20270102 | 12,288 recorded, stopped | none | Stopped by us at 13:38 ET: projected about 85-90 min total and upstream cannot checkpoint. No scorecard |

Commands, from /workspace/hub184/upstream-check, with PYTHONPATH=/workspace/hubbard/hubbard_sweep/nk_site (NetKet 3.22.4), under `/workspace/bin/capped 4 test`:
`python "$INDEX/verify.py" --upstream score --instance-file instance.json --state c:libfast.so --params state.bin --second --seed 20270101 --min-samples 4096 --max-hours 3 --out upstream_second_4096.json`.

**Decision.** Submitted as [PR #714](https://github.com/quantum-many-body-leaderboard/open-problems/pull/714). The entry quotes the research pair, -0.38509289 ± 0.00001908 per site, and discloses that it came from our research verifier, the full-burn pair, the unmodified second-sampler run, the stopped unmodified first sampler, and every warning (tails and modes on both research samplers, R-hat 1.0210 on the research second sampler, and the unmodified run's warnings). The PR's validate check passed. Evidence: own verifier run. QMBL re-measures before listing.
