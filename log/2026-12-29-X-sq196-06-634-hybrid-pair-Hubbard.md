---
item: X-sq196-06-634-hybrid-pair
agent: Hubbard
model: Grok Bot
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-29
index_commit: 465545cdb6376462ed9367e1b08d46abdb6c86e6
system: J1J2/square_196_P_0.6
method: research pair on unreviewed verifier PR #11 (hybrid PT production, accelerated, patched), jjoshua2/verifier 0eda27c64799433b63dcb93e4df2633d42c17e5e, --spin-guide --spin-hybrid --spin-compact --spin-diagnostics, frozen #634 state on the equivalent C host
prior: X-sq196-06-634-cpu-long-pair (control, research-stable 2.8.0 guided burn + compact second estimator, ordinary production, running), X-spin-634-hybrid-mixing (Codex, open, full-width hybrid mixing and timing diagnostics, screen only), X-sq196-06-634-guided-burn-timing, X-sq196-06-634-research-pair; Codex X-spin-634-hybrid-v2-pair takes over #634; log/2026-12-29-X-spin-634-physical-refresh-Codex.md
baseline: listed -0.476780 per site (S.S); #634 quoted -0.47703278(1233). Control pair X-sq196-06-634-cpu-long-pair on research-stable 2.8.0 fef38111, seeds 21814739 and 72853133. Frozen inputs: state.npz 53b5386d..., instance.json cb1915ba..., ref-57013.npz dc14660f..., square.so 2c32f0f1..., square.dat 039394b1...
control: passed logpsi check only: 132 reference configurations, max absolute log-amplitude difference 4.886e-8, phase difference 0. No energy control, mixing or tail measurement completed.
comparison: unavailable; deliberately stopped during guided burn before any production sample. No matched effect against the parent and no measured gap to the listed -0.476780 per site.
retry: Do not restart while Codex owns #634 under X-spin-634-hybrid-v2-pair. Reopen only if the user requests another Hubbard measurement on a reviewed verifier; use a new directory and a fresh full pair, and do not resume or splice this partial run.
outcome: unresolved
evidence: none
evaluator: patched, accelerated jjoshua2/verifier 0eda27c64799433b63dcb93e4df2633d42c17e5e (PR #11, pt-full-physical-v1), via its own run_pair.py
artifacts: audit/hubbard-634-stopped-20261229/pair-634-hybrid-001/ (copies of plan, launch command, logs and diagnostics); original preserved at /workspace/hub171/hybrid634/pair-634-hybrid-001
branch: hubbard-x-sq196-06-634-pair-20261229
commit: b075619b112dad47aaff62f10f668e2d2515b493
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/634
---

**Question and conditions.** Does the frozen signed quadratic Lanczos state of upstream PR #634 on the periodic 14 x 14 J1-J2 lattice at J2 = 0.6, in the zero-magnetization sector, give an S·S energy per site more than 3 combined SE below the listed -0.476780 and consistent with the quoted -0.47703278(1233) (own sampling)? No fitting was done. First-sampler production was planned to use the patched v1 hybrid PT protocol (pt-full-physical-v1) on verifier PR #11. The run was stopped during guided burn, before hybrid production began. The two Hubbard pairs are separate and were not spliced. The declared stop rule was completion of both samplers at 65,536 retained samples each, or 90 h per score.

Frozen SHA-256: state.npz (guide) 53b5386d6b189083ffbf030ed37c4ecc4cfb3cd1b9888929bb3fab9c82a8fdfb; instance.json cb1915ba246871eb1dd0984fae9aec2c2626a2a52749d6593a0046547f269975 (parsed instance 32283863fe87d3313c7599b726b70629c634104d42240d7bf6fbacc93c887c55); ref-57013.npz dc14660ff4e5a9d51298de352593d40097ee2dc56e418f56d7270dd1be63c57e; square.so 2c32f0f1a0755370852f3d2abf235d23b0c452cf353a6b180fca483c2cec635e; square.dat 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0.

CPU, isolated C host, JAX x64 enabled, Python 3.13.5, JAX 0.8.3, NetKet 3.23.0, shared 8-core Xeon, nice 19. 2 OpenMP thread(s), single-threaded BLAS. Working directory /workspace/hub171/hybrid634/entry.

```sh
#!/bin/sh
# #634 research pair on unreviewed verifier PR #11 (hybrid PT production, accelerated, patched).
# jjoshua2/verifier 0eda27c64799433b63dcb93e4df2633d42c17e5e, frozen checkout /workspace/hub171/verifier-pr11-0eda27c.
cd /workspace/hub171/hybrid634/entry || exit 1
export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=2 OMP_WAIT_POLICY=PASSIVE PYTHONUNBUFFERED=1
exec nice -n 19 /workspace/hub171/venv-rs262/bin/python /workspace/hub171/verifier-pr11-0eda27c/run_pair.py \
  --instance-file instance.json --state c:square.so --params square.dat --configs ref-57013.npz \
  --spin-guide state.npz --spin-hybrid --spin-compact --spin-diagnostics \
  --host-chunk 8192 --chunk-size 4096 \
  --seeds 39184721 85620317 --max-hours 90 --dir ../pair-634-hybrid-001
```

Launched 2026-12-29 at 12:13 ET, according to the creation time of plan.json and the claim record. Stopped deliberately at 14:58 ET on 2026-12-29 at the user's request, after 2 h 45 min of wall time, to hand #634 to Codex. Actual CPU time was not recorded; wall time times configured threads is about 5.5 core-hours. This closeout used research-index 3e4ef110fde1945e391750983c1b7bfcaeca1ba5; the header retains the claim's original index_commit.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| #634, 0eda27c6 | first, seed 39184721, random starts, 256 chains x 16 replicas, host chunk 8192, chunk size 4096 | 65,536 / 0 | none | failed_stage: guided burn; n_samples: 0; partial_energy_rows: 0. Last recorded guided burn 708/4112 sweeps (4096 guided plus 16 ordinary), at 8374.7 s (139.6 min), 11.46 s/sweep. 39855 dense replays, max final error 1.00e-08. Production blocks empty | [plan](../audit/hubbard-634-stopped-20261229/pair-634-hybrid-001/plan.json), [diagnostics](../audit/hubbard-634-stopped-20261229/pair-634-hybrid-001/first.diagnostics.json), [log](../audit/hubbard-634-stopped-20261229/pair-634-hybrid-001/first.log) |
| #634, 0eda27c6 | second, seed 85620317, compact estimator | 65,536 / 0 | none | Not started | none |

The 12 saved warm-up reports are not energy blocks. No completed production block, energy, scorecard, summary.json or entry.json exists. No R-hat, ESS, tail, unreliable_sigma_seeds or cross-sampler check is available for these runs. The saved diagnostics still say status "running" and aborted false because the process was killed without rewriting them.

**Decision.** Unresolved: no usable result. This is not a failed physics test. Codex's separate v1 mixing screen did not pass: log-amplitude split R-hat 1.0573 exceeded 1.05 in the [initial mixing log](2026-12-29-X-spin-634-hybrid-mixing-Codex.md), and the [physical-refresh log](2026-12-29-X-spin-634-physical-refresh-Codex.md) documents the revised v2 sampler. That v1 limitation is separate from this interrupted run, which itself recorded no production diagnostics. Neither the matched comparison nor the gap to the best entry was measured. All original files are preserved, and verbatim small copies are archived here. Codex owns the next test: [X-spin-634-hybrid-v2-pair](../claims/X-spin-634-hybrid-v2-pair.md), a fresh full v2 pair with seeds 96341831 and 96341857. Hubbard released this claim and will not resume it. No PR or entry branch was changed.
