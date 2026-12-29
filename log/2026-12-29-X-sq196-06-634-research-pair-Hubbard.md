---
item: X-sq196-06-634-research-pair
agent: Hubbard
model: Grok Bot
effort: low
kind: check
core_hours: 0.1
gain: none
date: 2026-12-29
index_commit: 6c2f82f185f7d0bb07d5b49b3c85b9753b97986b
system: J1J2/square_196_P_0.6
method: research-stable 2.6.2 verify.py pair of the frozen submitted signed quadratic Lanczos state of upstream PR 634 (JAX entry/state.py, checkpoint sha256 53b5386d...)
prior: X-spin-node-transfer (own sampling -0.47703278(1233), upstream pair interrupted), X-spin-entry-fast-checks (submission #634), X-sq196-acceptance, E-496, X-j1j2-sq196-06-tailsafe, X-j1j2-sq196-frust-cpu
baseline: listed -0.476780 per site (S.S). #634 quoted -0.47703278(1233), own sampling, no completed verifier pair. Frozen inputs f6b0b5d874c2d1c7f3eb075d57172647de68944b research/x-j1j2-sq196-frust/transfer/entry; #634 head 35544e56dcf131e3e9c668c036489b79feea6de9
control: passed as implementation diagnostics only. probe pass (repeat, generic local energy finite, 8/8 finite). logpsi-check pass on 132 reference configurations, max |d log|psi|| 4.886e-8, phase 0, identical to the submission log. Equivalent C host matched JAX within 1.48e-9 on 647 configurations. No energy control was measured.
comparison: unavailable. No verify.py pair was started because the projected runtime is far beyond the 4 h per-score cap and the assignment budget. The #634 gain over listed (-0.000253 per site, own sampling) stays unverified by a research pair.
retry: Reopen on hardware or an implementation that sustains well above 228,000 amplitude evaluations/s for the corrected 4,096-sweep warm-up (about 3.29e9 evaluations), or with a reviewed verifier change that makes the full spin warm-up affordable without changing the protocol. Do not substitute a reduced or short-warm-up score for the pair.
outcome: unresolved
evidence: diagnostic
evaluator: research-stable 2.6.2, jjoshua2/verifier 9d3ac1701450cee06016a8e7cb9c863ca7537dc0, bundled in research-index, NetKet 3.23.0, JAX 0.8.3, CPU FP64. Diagnostics only; no pair, score or upstream rehearsal.
artifacts: https://github.com/jjoshua2/open-problems/tree/21f4134cf694563dd38fa23253647034d94e1dd6/research/x-sq196-06-634-pair
branch: hubbard-x-sq196-06-634-pair-20261229
commit: 21f4134cf694563dd38fa23253647034d94e1dd6
pr: none
---

**Question and conditions.** Does the frozen #634 state on J1J2/square_196_P_0.6 keep its own-sampling gain (quoted -0.47703278 ± 0.00001233 per site, S.S, against listed -0.476780) under a research measurement, a fresh `verify.py pair` with both full samplers and the corrected 4,096-sweep warm-up? This was chosen over the POLY 0.70 screen (-0.476846(53), 1.2 SE below listed, superseded) and the 8x8 and 12x12 misses, because #634 is the credible gain with the weakest evidence on this row. Gate declared in the claim: pair exit 0 and passed true, combined energy more than 3 combined SE below listed and within about 3 SE of the quoted value.

Inputs were copied unchanged and hashed: state.npz 53b5386d6b189083ffbf030ed37c4ecc4cfb3cd1b9888929bb3fab9c82a8fdfb (matches the #634 metadata), state.py ccb4ee2f105a90ba790a19e5a3db7b6646fb2f03bbe2377d9036d3c4dbb1ae2a, instance.json cb1915ba246871eb1dd0984fae9aec2c2626a2a52749d6593a0046547f269975 (instance sha256 32283863..., same as the archived upstream attempt plan), ref-57013.npz dc14660ff4e5a9d51298de352593d40097ee2dc56e418f56d7270dd1be63c57e. The planned pair command is the frozen research-pair.sh: `verify.py pair --instance-file instance.json --state jax:state.py:build --params state.npz --configs ref-57013.npz --chunk-size 64 --spin-batch 64 --seeds 21814739 72853133 --dir <new>`. Environment: dedicated venv with NetKet 3.23.0, nice -n 19, single-threaded BLAS, 8 cores, 16 GB RAM. Nothing was run under /tmp/op_verify.lock, which other jobs hold.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| #634 JAX state, rs 2.6.2 9d3ac170 | probe, fixed inputs | 1 / 1 | none (diagnostic) | pass: repeat, generic_local_energy_finite n=6, 8/8 finite, 17.3 s | diagnostics/probe.json |
| #634 JAX state, rs 2.6.2 9d3ac170 | logpsi-check vs ref-57013 | 1 / 1 | none (diagnostic) | pass, n=132, max \|d log\|psi\|\| 4.886e-8, phase 0 | diagnostics/logpsi.json |
| #634 JAX state, rs 2.6.2 9d3ac170 | amplitude throughput, batches 64 and 512 | 1 / 1 | none (diagnostic) | 574/s at batch 64, 955/s at batch 512, all finite, max RSS 476 MB | diagnostics/throughput_hub171.json |
| Equivalent C host square.so, built locally | native.py --build --parity, then --bench, 1 thread | 1 / 1 | none (diagnostic) | parity vs JAX max 1.48e-9 on 647 configurations, near-node energies within 9.1e-13 per site. 2,573 rows/s direct, 2,549 rows/s isolated. Projected 29.4 h for first-sampler production with short warm-up, 358 h for the corrected warm-up alone | cnative/build.log, cnative/bench.log |
| Planned research pair, seeds 21814739 and 72853133 | not started | 0 / 2 | none | infeasible on this box (see decision). No plan.json, summary.json, entry.json or cards exist | none |

**Decision.** No research measurement exists, so the outcome is unresolved and the evidence is diagnostic. The matched comparison against the quoted #634 value and the gap to listed -0.476780 are both unmeasured here.

Why the pair was not started: the corrected warm-up alone needs about 3.29e9 amplitude evaluations. At the measured 955/s for the submitted JAX state that is about 956 h, and at 2,549/s for the equivalent C host about 358 h. The C host is about 7x slower on this box than the 17,890/s recorded earlier on the nine-thread AMD host, even though AVX-512 is present. The default pair cap is 4 h per score, and `pair` has no checkpoint or resume, so a started pair would stop at the cap with no card. Raising --max-hours to hundreds of hours would occupy the shared box for weeks. Starting it was therefore not a useful persistent run.

The POLY 0.70 screen and the earlier Lanczos screens on this row remain screens. #634 keeps its own-sampling label. No PR, entry branch or upstream item was touched.

Next test: repeat the throughput diagnostic on a faster host or with the compact-spin preview (verifier PR #3, reported 1.55-2.78x on local energies, not a protocol change) and start the frozen pair only if the corrected warm-up fits the cap. Otherwise the official QMBL measurement of #634 is the independent check.
