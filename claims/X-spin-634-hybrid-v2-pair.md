---
item: X-spin-634-hybrid-v2-pair
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-29T18:13Z
branch: research-stable
index_commit: 369e5b918fed46f40d27137d4936aef2fc5824d1
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Full CPU research pair, corrected PT v2 with four physical refreshes, C host deduplication if validated, compact independent second estimator
prior: X-spin-634-physical-refresh, X-spin-634-hybrid-mixing, X-sq196-06-634-guided-burn-timing, E-496
baseline: Frozen state at f6b0b5d8, square.dat SHA256 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0, stable fff2a682
change: Separate full pair on the merged stable runtime using new seeds 96341831 and 96341857, diagnostics and trace, standard warm-up. Keep both live pairs unchanged.
gate: Require exit zero, passed true, both full cards and agreement. Inspect all tails, mixing and unreliable uncertainties before claiming any gain over -0.476780 per site at three combined SE.
budget: One fresh sequential pair with 90 hours per sampler CPU wall cap. No reroll, no switching commits or combining cards. Stop at completion, failure or timeout.
---

**Overlap check.** X-sq196-06-634-cpu-long-pair and X-sq196-06-634-hybrid-pair own the ordinary and v1 runs. X-spin-tail-stability holds the earlier guide feasibility checks. X-j1j2-sq144-sq256-lef covers training. This assignment uses the frozen signed state, with separate reservations for v2 energy replay, the v2 full pair and guide performance. No submission changes.

**Progress.** 2026-12-29T18:13Z reserved.

**2026-12-29 18:24 UTC.** Launched once in the dedicated spin3/pair634 workspace with [index f3976efa](https://github.com/jjoshua2/open-problems/commit/f3976efab534da6470db86e9de407e7320c9b028) and [verifier 2.9.1](https://github.com/jjoshua2/verifier/commit/0cc96966e85493fce7f28d19c43e365bd15eec0d). [Frozen plan](../audit/spin-634-v2/plan.json) and [all 132 C reference checks](../audit/spin-634-v2/logpsi.json) are archived. State and checkpoint match the ordinary and v1 controls. This uses the merged [C input reuse](../log/2026-12-29-X-spin-634-host-v2-Codex.md) and v2 sampler. The [experimental guide](X-spin-634-burn-kernel.md) stays out of this pair.

The first score reached [guided sweep 4](../audit/spin-634-v2/burn-progress.json) of 4,096 plus 16 ordinary sweeps after 215.3 s on a shared Xeon. 250 dense replays, max final error 9.99e-09. Compilation and concurrent tests affected these times. The cold forecast of 61.2 h for guided burn is provisional. Check the next warm chunk at sweep 68 before using it. Both samplers require 65,536 retained samples. No score or gain yet. Retain the attempt on termination or timeout. Do not splice, restart, resume from a diagnostic or promote the short mixing screen.

**December 29 follow-up.** [Session unavailable, result unresolved](../log/2026-12-29-X-spin-634-hybrid-v2-pair-Codex.md). Last visible report at guided sweep 4. No exit status or score. Confirm the original process and results before any new dispatch. There is no restorable sampler state in the 2.9.1 diagnostics.

**Recorded command.** Historical launch only. Do not dispatch another copy. Six OpenMP threads, nice +8, passive waiting, single-threaded BLAS, JAX x64, FP64 isolated host. From the frozen entry directory with a fresh output directory and pinned index:

```sh
python "$INDEX/verify.py" pair --instance-file instance.json --state c:square.so --params square.dat \
  --configs ref-57013.npz --spin-guide state.npz --spin-hybrid --spin-host-dedup --spin-compact --spin-trace \
  --host-chunk 8192 --chunk-size 4096 --seeds 96341831 96341857 --max-hours 90 --dir "$RUN/results"
```

For follow-up in this workspace inspect `spin3/pair634/runner.log`, `exit.status` and the files inside `results/` including first and second logs, progress, diagnostics, both scorecards, entry and summary. Inspect failures, nonfinite fields, unreliable sigma, tails, chain concentration, movement, acceptance and agreement before closing this claim and writing the final log.

**2026-12-29 20:43 UTC.** Confirmed the attempt ended without a score. Session unavailable, neither runner.log nor results/first.log held open. A separate writer on the same filesystem was detected by the same exclusive lease probe. The runner keeps the stage log open for the whole child process. The [replacement](X-spin-634-fast-resume-pair.md) uses independent seeds and a fresh directory. Preserve the original files.
