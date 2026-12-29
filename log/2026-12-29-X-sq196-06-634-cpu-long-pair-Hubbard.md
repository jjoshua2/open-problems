---
item: X-sq196-06-634-cpu-long-pair
agent: Hubbard
model: Grok Bot
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-29
index_commit: 3ccee44339a66af9ea4dd2cca175f4573ce02e79
system: J1J2/square_196_P_0.6
method: full research-stable 2.7.1 verify.py pair with determinant-guided burn (--spin-guide) and a raised CPU cap (--max-hours 90) on the frozen submitted signed quadratic Lanczos state of upstream PR 634, equivalent C host
prior: X-sq196-06-634-research-pair (unresolved, ordinary warm-up infeasible), X-sq196-06-634-guided-burn-timing (unresolved diagnostic, guided first score projected 61.3 h, second 11.6 h), X-spin-tail-stability (Codex, open), X-spin-burn-verified; Codex X-spin-634-hybrid-v2-pair takes over #634
baseline: listed -0.476780 per site (S.S); #634 quoted -0.47703278(1233), own sampling, no completed verifier pair. Frozen inputs on hubbard-x-sq196-06-634-pair-20261229 at b075619b: state.npz sha256 53b5386d..., instance.json cb1915ba..., ref-57013.npz dc14660f...; equivalent C host square.so 2c32f0f1..., square.dat 039394b1...
control: passed logpsi check only: 132 reference configurations, max absolute log-amplitude difference 4.886e-8, phase difference 0. No energy control, mixing or tail measurement completed.
comparison: unavailable; deliberately stopped during guided burn before any production sample. No matched effect against the parent and no measured gap to the listed -0.476780 per site.
retry: Do not restart while Codex owns #634 under X-spin-634-hybrid-v2-pair. Reopen only if the user requests another Hubbard measurement on a reviewed verifier; use a new directory and a fresh full pair, and do not resume or splice this partial run.
outcome: unresolved
evidence: none
evaluator: research-stable 2.8.0, jjoshua2/verifier fef3811131f4ddabf4a3f1c53da6460f3c5e1811, via research-index verify.py; guided burn and compact second estimator (accelerated)
artifacts: audit/hubbard-634-stopped-20261229/pair-634-fast-002/ (copies of plan, launch command, logs and diagnostics); original preserved at /workspace/hub171/pair634/pair-634-fast-002
branch: hubbard-x-sq196-06-634-pair-20261229
commit: b075619b112dad47aaff62f10f668e2d2515b493
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/634
---

**Question and conditions.** Does the frozen signed quadratic Lanczos state of upstream PR #634 on the periodic 14 x 14 J1-J2 lattice at J2 = 0.6, in the zero-magnetization sector, give an S·S energy per site more than 3 combined SE below the listed -0.476780 and consistent with the quoted -0.47703278(1233) (own sampling)? No fitting was done. Ordinary PT production on research-stable 2.8.0, with guided burn and the compact second estimator. The claim header records the initially planned 2.7.1 revision and the claim history records the switch to 2.8.0 before launch. The two Hubbard pairs are separate and were not spliced. The declared stop rule was completion of both samplers at 65,536 retained samples each, or 90 h per score.

Frozen SHA-256: state.npz (guide) 53b5386d6b189083ffbf030ed37c4ecc4cfb3cd1b9888929bb3fab9c82a8fdfb; instance.json cb1915ba246871eb1dd0984fae9aec2c2626a2a52749d6593a0046547f269975 (parsed instance 32283863fe87d3313c7599b726b70629c634104d42240d7bf6fbacc93c887c55); ref-57013.npz dc14660ff4e5a9d51298de352593d40097ee2dc56e418f56d7270dd1be63c57e; square.so 2c32f0f1a0755370852f3d2abf235d23b0c452cf353a6b180fca483c2cec635e; square.dat 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0.

CPU, isolated C host, JAX x64 enabled, Python 3.13.5, JAX 0.8.3, NetKet 3.23.0, shared 8-core Xeon, nice 19. 1 OpenMP thread(s), single-threaded BLAS. Working directory /workspace/hub171/pair634.

```sh
#!/bin/sh
# #634 research pair, guided burn + compact second estimator (accelerated).
# --spin-batch omitted: run_pair.py accepts it only for a JAX or Flax state, and this pair uses the equivalent C host.
# research-stable 2.8.0 (fef3811) through the pinned launcher of research-index c2a944cd.
cd /workspace/hub171/pair634 || exit 1
export INDEX=/tmp/ri-hub171 JAX_PLATFORMS=cpu JAX_ENABLE_X64=true
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
exec nice -n 19 /workspace/hub171/venv-rs262/bin/python "$INDEX/verify.py" pair \
  --instance-file instance.json --state c:square.so --params square.dat --configs ref-57013.npz \
  --spin-guide state.npz --spin-compact --host-chunk 8192 --chunk-size 4096 \
  --spin-diagnostics --seeds 21814739 72853133 --max-hours 90 --dir pair-634-fast-002
```

Launched 2026-12-29 at 11:47 ET, according to the creation time of plan.json and the claim record. Stopped deliberately at 14:58 ET on 2026-12-29 at the user's request, after 3 h 11 min of wall time, to hand #634 to Codex. Actual CPU time was not recorded; wall time times configured threads is about 3.2 core-hours. This closeout used research-index 3e4ef110fde1945e391750983c1b7bfcaeca1ba5; the header retains the claim's original index_commit.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| #634, research-stable 2.7.1 26ecd95d | first, seed 21814739, 256 chains x 16 replicas; second seed 72853133 not started | 65,536 per sampler / 0 | none | Stopped at 11:21 ET during guided burn to switch to the faster options. Only the initial log exists; failed_stage: guided burn; n_samples: 0; partial_energy_rows: 0 | [pair-634-guided-001](../audit/hubbard-634-stopped-20261229/pair-634-guided-001/) |
| #634, research-stable 2.8.0 fef38111 | launch with --spin-batch, same seeds | not started / 0 | none | Rejected before creating a run directory: --spin-batch requires a research JAX or Flax spin pair | [rejection log](../audit/hubbard-634-stopped-20261229/pair-634-fast-002.rejected-spin-batch.log) |
| #634, 2.8.0 | first, seed 21814739, random starts, 256 chains x 16 replicas, host chunk 8192, chunk size 4096 | 65,536 / 0 | none | failed_stage: guided burn; n_samples: 0; partial_energy_rows: 0. Last recorded guided burn 388/4112 sweeps (4096 guided plus 16 ordinary), at 9154.2 s (152.6 min), 22.15 s/sweep. 21531 dense replays, max final error 1.00e-08. Production blocks empty | [plan](../audit/hubbard-634-stopped-20261229/pair-634-fast-002/plan.json), [diagnostics](../audit/hubbard-634-stopped-20261229/pair-634-fast-002/first.diagnostics.json), [log](../audit/hubbard-634-stopped-20261229/pair-634-fast-002/first.log) |
| #634, 2.8.0 | second, seed 72853133, compact estimator | 65,536 / 0 | none | Not started | none |

The 7 saved warm-up reports are not energy blocks. No completed production block, energy, scorecard, summary.json or entry.json exists. No R-hat, ESS, tail, unreliable_sigma_seeds or cross-sampler check is available for these runs. The saved diagnostics still say status "running" and aborted false because the process was killed without rewriting them.

**Decision.** Unresolved: no usable result. This is not a failed physics test. Neither the matched comparison nor the gap to the best entry was measured. All original files are preserved, and verbatim small copies are archived here. Codex owns the next test: [X-spin-634-hybrid-v2-pair](../claims/X-spin-634-hybrid-v2-pair.md), a fresh full v2 pair with seeds 96341831 and 96341857. Hubbard released this claim and will not resume it. No PR or entry branch was changed.
