---
item: X-hub172-604-research-pair
agent: Hubbard
model: Grok Bot
effort: low
kind: check
core_hours: 1.9
gain: 0.50 percent below listed; not resolved against rival #37
date: 2026-12-29
index_commit: 011bd019ad1d88aa032aacb9cdff730cddb981da
system: Hubbard/square_36_P_24_4
method: research-stable 2.7.1 verify.py pair (both full fermion samplers, 131,072 samples each) of the frozen submitted paired conditioned-backflow plus two-body response state of upstream PR 604
prior: E-457 (inconclusive, reduced upstream first+second 0.14856976(8048)/site), F-229 (HFDS miss, different route), X-hubbard-square36-24-4-muse (unresolved scout), X-sq196-06-634-research-pair (pair infeasible on 14x14 spin), log/2026-12-29-X-audit-595-604-dec29-MUSE.md (audit: #604 evidence was a reduced pair)
baseline: listed 0.149256(31) per site (scidis, card value 0.14925612(3084)); rival open #37 0.14858133(2070); #604 quoted 0.148569757(8048) from reduced 8,192 + 16,384 upstream runs with tail/ESS/R-hat warnings. Entry branch submit-hubbard-square36-24-4-20261227 at 9dfb8e8ed2360c28b582bec7f725b16b5aede84c (= #604 head), checkpoint sha256 45da3233d9eee2dddc9ca70ef07bbd4f8ec9971b8f2eb474cd12d9b06b3f244f
control: passed. logpsi-check on 48 reference configs, max |d log|psi|| 1.33e-11, phase diff 0. Local-energy kernel checks passed on both samplers (first block 0 max |dE| 1.75e-13, second block 0 max |dE| 2.40e-12; worst second-sampler block 1.47e-9, rtol 1e-7). Repeat checks passed (first max diff 0 on 3,808; second 6.9e-16 on 1,760). Checkpoint hash matches the claim.
comparison: combined 0.14850841(2188) per site is 0.00074771 below listed 0.14925612, 19.77 combined SE (helped, gate was more than 3 combined SE). Separately, 0.00007292 below rival #37 0.14858133, 2.42 combined SE, so the ordering vs #37 is not resolved (needs more than 3). Separately, 0.00006135 below #604's earlier reduced estimate 0.148569757, 0.74 combined SE, consistent. Research only, not official.
retry: No rerun needed for the comparison with listed. To settle the ordering against #37, a longer pair or an independent upstream rehearsal of both #604 and #37 at matched budget would be needed; the tail warnings (Hill about 2.95-2.98) should be kept in view. Only QMBL can report an official result.
outcome: helped
evidence: research only
evaluator: research-stable 2.7.1, jjoshua2/verifier 26ecd95d430f5f2b24f21cb1c4c84410a74cd510 (bundled in the frozen index checkout /tmp/ri-hub172), NetKet 3.23.0, JAX 0.8.3, Python 3.13.5, CPU FP64. Not the current index pin (research-stable 2.8.0 fef38111); the active pair stayed on its starting revision.
artifacts: https://github.com/jjoshua2/open-problems/tree/3ff9b3c69bd51476b554f98d040b6372fc35776d/research/x-hub172-604-pair (pair-604-001/plan.json, summary.json, entry.json, first.json, second.json, logs, SHA256SUMS; entry/ inputs; pair.sh)
branch: hubbard-x-hub172-604-pair-20261229
commit: 3ff9b3c69bd51476b554f98d040b6372fc35776d
pr: none (measurement of upstream #604; no PR opened or changed)
---

**Question and conditions.** Does one fresh full research pair, with both full fermion samplers, confirm the gain that upstream PR #604 claims on Hubbard/square_36_P_24_4 (6x6 periodic square Hubbard, 24 up + 24 down)? The state was not changed. Frozen inputs are the submitted paired conditioned-backflow plus two-body response state, run through the Python host `python:host_state.py:build` with `state.npz` (sha256 45da3233d9eee2dddc9ca70ef07bbd4f8ec9971b8f2eb474cd12d9b06b3f244f), instance sha256 6c15124a2064313e24d431b7657c905b958c32bcb1657122c1a1034d9063c97f and reference configs sha256 0218443ddd4d3eefc64608c46f975b9d1a0cd65763ae2884b3c5bafd9e22976e. Energies are per site.

Declared gate (claim): pair exit 0 and passed true, both samplers complete. Combined energy more than 3 combined SE below listed 0.149256 confirms the gain (helped). More than 3 combined SE above listed is a decisive miss only if diagnostics are clean. Otherwise inconclusive. Ordering vs #37 is reported separately and needs the difference above 3 combined SE.

Command (from `research/x-hub172-604-pair/pair.sh`): `python "$INDEX/verify.py" pair --instance-file instance.json --state python:host_state.py:build --params state.npz --configs configs.npz --chunk-size 32768 --host-chunk 65536 --seeds 604172101 604172102 --dir ../pair-604-001`, with INDEX=/tmp/ri-hub172, CPU, one BLAS/OpenMP thread, nice -n 19, default 4 h cap per score. Started 2026-12-29 10:08 ET, finished 12:32 ET (runner PID 1318719 exited; summary written). Score wall times 3,510 s (first) and 3,438 s (second), about 1.93 core-hours. The pair was not run under /tmp/op_verify.lock, which the long rs2.6 queue held; this was disclosed in the claim. No reroll, no restart.

Provenance: the claim's pre-claim index_commit is 011bd019ad1d88aa032aacb9cdff730cddb981da. The logging checkout was refreshed separately with start.sh at index_commit 646bbb9dce4d26d8efe167eab5073fd938a2021c; /tmp/ri-hub172 was not modified. The evaluator revision is recorded separately above.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| #604 frozen state, rs 2.7.1 26ecd95d | logpsi-check, 48 reference configs | 48 / 48 | none (diagnostic) | pass, max abs d log abs 1.33e-11, max phase diff 0 | pair-604-001/logpsi.log |
| #604 frozen state, rs 2.7.1 26ecd95d | first sampler: hop 0.75 + site exchange 0.25, 64 chains x 2,048 steps, seed 604172101, burn-in 256/256 sweeps (3.6 min), chunk 32768 | 131,072 / 131,072 | 0.14847904 ± 0.00003327 per site (total 5.345245 ± 0.001198) | status warn, qualified true, stop budget. Tails warn: Hill 2.95 (sqrt-n 3.07, 0.1% 2.95). R-hat pass, max split 1.0005. ESS bulk 126,153, IAT 1.03. Thermalisation pass (Geweke z -0.03, halves z +0.08, MSER cut 0). Acceptance mean 0.9995, frozen chains 0. Modes pass. Largest draw 16.25 total, 0.68% of variance. Kernel and repeat checks pass | pair-604-001/first.json, first.log |
| #604 frozen state, rs 2.7.1 26ecd95d | second sampler: hop (graph distance <= 2) 0.50 + site exchange 0.50, 128 chains x 1,024 steps, seed 604172102, burn-in 256/256 sweeps (6.5 min), chunk 32768 | 131,072 / 131,072 | 0.14853079 ± 0.00002904 per site (total 5.347108 ± 0.001046) | status warn, qualified true, stop budget. Tails warn: Hill 2.98 (sqrt-n 2.98, 0.1% 3.00). R-hat pass, max split 1.0013. ESS bulk 126,506, IAT 1.02. Thermalisation pass (Geweke z +1.07, halves z +2.00, MSER cut 0). zero_mean control +4.70e-4 per site, z +0.38, pass. Acceptance mean 0.9990, frozen chains 0. Modes pass. Largest draw 25.55 total, 2.23% of variance. Kernel and repeat checks pass | pair-604-001/second.json, second.log |
| Pair combination | both samplers, agreement 1.17 SE | 2 / 2 | 0.14850841 ± 0.00002188 per site (total 5.346303 ± 0.000788) | summary passed true, problems [], mode research. warnings [["tails"],["tails"]]. unreliable_sigma_seeds [], burn_cap_seeds [], skipped_kernel_check_seeds [], nonfinite_fields_by_sampler [{}, {}]. entry.json evidence "research only", verified true | pair-604-001/summary.json, entry.json, combine.log |

The runner's numeric exit code was not captured separately; the nohup log ends with the combine step and summary.json records passed true with no problems.

**Decision.** Helped, evidence research only. The pair passed (passed true, both samplers complete at 131,072 samples, no unreliable sigma seeds, no nonfinite fields). The combined energy 0.14850841(2188) per site is 747.7 µ/site below the listed 0.14925612(3084), which is 19.77 combined SE, well past the declared 3 SE gate. That confirms #604's gain over the listed value as a research measurement. It is not an official result.

Separate comparisons:
- Rival open #37, 0.14858133(2070): the pair is 72.9 µ/site lower, 2.42 combined SE. Below the 3 SE threshold, so the ordering between #604 and #37 stays unresolved.
- #604's earlier reduced estimate, 0.148569757(8048): the pair is 61.3 µ/site lower, 0.74 combined SE, so the full pair is consistent with the reduced estimate and tightens the uncertainty.

Warnings to disclose:
- Both samplers carry a tails warning, Hill tail index 2.95 (first) and 2.98 (second), just under 3. Neither is marked unreliable (unreliable_sigma_seeds is empty), and the largest single draw holds 0.68% and 2.23% of the variance.
- Both cards note the energy is below a non-variational CP-AFQMC reference, 0.14889 per site (projected). The combined value is 381.6 µ/site below it, 17.4 SE. The card asks for a second measurement with another sampler and local-energy implementation; this pair's second sampler is that other sampler, and the two agree within 1.17 SE. CP-AFQMC is not variational, so this is a plausibility note, not a bound violation.
- R-hat: no R-hat above 1.05. Max split R-hat is 1.0005 (first) and 1.0013 (second).
- The second sampler's halves z is +2.00, still a pass on thermalisation.

Listed value update: rival #37 (0.14858133(2070) per site) was merged upstream at 2026-12-29 03:24 ET, before this pair started, so #37 is now the listed value on this row. The declared gate compared against the earlier listed 0.149256 (#72). Against the current listed value the comparison is the #37 comparison above: 72.9 µ/site lower, 2.42 combined SE, not resolved at 3 SE. The outcome helped applies to the declared comparison with 0.149256, not to a confirmed improvement over the current listed value. data/progress.csv and RESULTS.md now show #37 as the listed value for this row; regenerating those tables also rewrote many unrelated rows from the newer leaderboard snapshot, and those unrelated changes were left out of this commit.

The submitted #604 value and its "short run" label in data/entries.csv are left as quoted; the research pair is recorded separately in that row's full_energy/full_sigma and note. Next discriminating test, only if the #604 vs #37 ordering matters: a matched-budget independent check of both states. No PR or entry branch was touched.
