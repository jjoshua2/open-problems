---
item: X-verifier-495-runtime
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-31
index_commit: ca5ba8e6e1aa7fcc1154599fbc991e21f58eb6b4
system: HEG3D/fcc_226_P_113_113_30
method: Check the c891214b capped3d time budget after the frozen PR 495 ordinary fallback
prior: X-verifier-dec31-release-audit, Q-15, X-q15-checks-226, X-light-audit-495-muse
baseline: Frozen −0.0226265 ± 0.00000023 Ha/e. Checkpoint 5964491511c206bec6b5f15bba0ba6b3231b9ae43b9b49b07c3f47ed781c6c8f
control: Frozen weights select capped3d here. Four synthetic positions agree with the isolated package. All 11 targeted tests passed.
comparison: Original replay incomplete. No energy from diagnostic positions or unfinished blocks.
retry: Closed after four incompatible hosts. No further launch under this reservation.
outcome: unresolved
evidence: diagnostic
evaluator: c891214b39fe8553cf8048f8b17064a99b8b651e, unchanged scorer 3ed2ca8b3f551ffc489cb9070847cacaa5750ce34fb511013160ed021c9bbd15
artifacts: audit/verifier-dec31-release/time_495.json and gate_495.json, original job 164291090836
branch: audit/dec31-heg495-budget
commit: 4ea6edbf2b1e4986d86e7af13690738b8fb89207
pr: none
---

## Why the mixed-gas replay stopped

[Original run](https://github.com/jjoshua2/verifier/actions/runs/53056540980/job/164291090836) · [first card](../audit/verifier-dec31-release/jobs/53056540980/164291090836/495/first.json) · [full decision](../audit/verifier-dec31-release/jobs/53056540980/164291090836/495/summary.json) · [GitHub artifact](https://github.com/jjoshua2/verifier/actions/runs/53056540980/artifacts/18380685700). The kernel availability check requires avx512f, avx512dq, avx512bw and avx512vl. The runner did not expose all four. The packaged state ran on the ordinary path. The log reports 1,658 of 9,650 warm-up spin exchanges accepted per chain. The time gate fired during local energy. The incomplete card lacks final exchange, derivative, crowded-start, spin-order and closing evidence. Its rejection reproduced with c891214b. Preserve the earlier [solver checks](2026-12-25-X-q15-checks-226-CLAUDE.md) separately.

| Attempt | Conditions | Result |
|---|---|---|
| Original 20290495 then 20300495 | 128 chains, 226 moves per draw, chunk 64, four-hour cap per measurement | 9,650 burn moves in 8,862.9 s. At 15,842.72 s, zero complete draws and 512 partial energy rows. Second skipped. |
| Compiled timing on synthetic seed 495 | Three warmed windows per operation, four CPU threads | [Raw timings](../audit/verifier-dec31-release/time_495.json). Median projections 0.63 and 1.60 hours before gates. |
| Isolated derivative control on synthetic seed 495 | Four positions, x64, chunk 4 | [Maximum absolute errors and costs](../audit/verifier-dec31-release/gate_495.json). Log magnitude 2.73e−12, phase zero, local energy 2.56e−13 Ha per cell. Both kinetic paths finite. |
| [One replacement workflow](https://github.com/jjoshua2/verifier/actions/runs/53086560365) | Fresh pair, original seeds, inputs, four-hour cap per score, 65,536 draws each. Chunk 4 and four OpenMP threads. | Host checks exhausted. No sampler started. |

## Reproduction and limits

Use the [original manifest](https://github.com/jjoshua2/verifier/blob/c891214b39fe8553cf8048f8b17064a99b8b651e/mixed-records.json) for the three digest-checked files under `original/` at c891214b. Python 3.12.16, NumPy 2.5.3, JAX 0.8.3, AMD EPYC 9V74 with the required instruction flags. The [timing probe](../audit/verifier-dec31-release/time_495.py) and [independent check](../audit/verifier-dec31-release/gate_495.py) took 12.9 and 98.1 seconds here. No production seed, chain, training or ranking was used in these controls.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_WAIT_POLICY=passive
export JAX_ENABLE_X64=1 JAX_PLATFORMS=cpu PYTHONPATH="$PWD"
A="$INDEX/audit/verifier-dec31-release"
taskset -c 0-3 python "$A/time_495.py" original/instance.json original/params.npz
taskset -c 0-3 python "$A/gate_495.py"
taskset -c 4-7 python -m pytest -q tests/test_heg_kernels.py -k 'capped3d or automatic_choice or state_loaded'
```

The projection uses the observed first burn and minimum 1,021,520 one-electron burn moves, plus 512 × 226 production moves per sampler. It includes spin exchanges in warm-up and 16 per saved step. At the measured rates, two sets of 256 derivative controls add about 1.28 hours, giving 3.51 hours before other overhead. Production mixing, random draw generation, slower CPUs, compilation and extra warm-up can cost more. All 11 targeted kernel tests passed in 102.97 s. A simulated wrapper test rejected a rerun and unavailable ISA, checked the manifest and selected the pinned kernel before invoking a stub, then propagated the failure status.

[Only the workflow and launcher changed](https://github.com/jjoshua2/verifier/commit/4ea6edbf2b1e4986d86e7af13690738b8fb89207). Up to four serial host checks may look for the required CPU. Only an incompatible preflight permits another host check. Use the one scoring job ID for the recovery row in workflow_jobs.csv. Keep CPU-only skips in this log. The 340-minute step inside a 354-minute job retains both full sampler checks and the unmodified fallback logic. If either card uses a compiled kernel the pair must remain accelerated, with no verified, claim-ready or record designation. Do not turn a time failure into a physical discrepancy.

## Host outcome

The bounded recovery ended unresolved. The following [workflow](https://github.com/jjoshua2/verifier/actions/runs/53086560365) jobs checked for processor support. Each host stopped at the first missing flag, avx512f. A successful host check here means the script correctly skipped the unsupported runner. It carries no scoring evidence.

| Host | Job | UTC on January 1 | Measurement |
|---|---|---|---|
| 1 | [164388204626](https://github.com/jjoshua2/verifier/actions/runs/53086560365/job/164388204626) | 04:17:47 | Skipped |
| 2 | [164390873607](https://github.com/jjoshua2/verifier/actions/runs/53086560365/job/164390873607) | 04:19:12 | Skipped |
| 3 | [164391357904](https://github.com/jjoshua2/verifier/actions/runs/53086560365/job/164391357904) | 04:22:18 | Skipped |
| 4 | [164392376556](https://github.com/jjoshua2/verifier/actions/runs/53086560365/job/164392376556) | 04:27:09 | Skipped |

[Job 164393952416](https://github.com/jjoshua2/verifier/actions/runs/53086560365/job/164393952416) confirmed exhaustion at 04:51:05 UTC. There is no scoring job for the recovery in workflow_jobs.csv, no cards, exchanges, derivative checks or crowded starts. Keep the original time failure and withhold comparison. No additional run.
