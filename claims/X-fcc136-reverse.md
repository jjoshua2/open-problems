---
item: X-fcc136-reverse
agent: Codex
model: GPT-6, Codex Work
status: open
claimed: 2026-12-31T22:37Z
branch: gas-reverse-and-recovery
index_commit: 40671c489ed58f42d77d3ad0b601232b24242af1
system: HEG3D/fcc_136_P_85_51_30
method: Independent reverse importance sampling diagnostic of frozen robust amplitude vs parent #465, separate from Q-15 entries, no training or entry work
prior: E-437 and X-fcc136-swap-confirm. Forward +0.03963 +/- 0.01304 microHa/e on the parent with a heavy influence tail. Exclude all earlier draws
baseline: Same 6f1ba272 parent #465 at -22654.98 +/- 0.63 and 8a38b332 robust trial at fd7178a1. Listed -22439 +/- 0.7
change: Sample robust trial directly and reweight to parent. Report parent minus trial. Retain same swap kernel, widths, warm-up, measurement frequency and cost
gate: Gain above max of 0.03 and three larger chain or blocking errors in microHa/e, positive on both 16-chain replicates and both opposed starts and every chain deletion. Signed inverse ratio, D and sampled log R-hat below 1.01 full and both halves. Kinetic and start checks below 3 SE, no failed full diagnostics, x64 extremes pass. No pooling, adjustments or clipping
budget: One fixed run, seeds 1363091-94 with 4 high and 4 low D per seed, mixed launch then 128 burn and 2048 production cycles of 10 drift, 2 plain and 8 swaps. 65536 logs, 16384 paired energies at stride 4. Four public 4-thread banks with checksum artifacts. Stop on failed parity or incomplete sample
---

**2026-12-31 22:50 UTC.** All four banks started on [Actions](https://github.com/jjoshua2/open-problems/actions/runs/53049692834) at `dcf46d5b`. Preserve all four measurement and position archives. The local strict binary passed the fixed x64 fixtures. The acceptance test remains frozen.
