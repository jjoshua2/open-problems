---
item: X-heg-fine-pairs
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-30T02:49Z
branch: codex/heg-fine-pairs
index_commit: a46dae7fca6ad3dbacde7d0c3fed48ac0d99470c
system: HEG2D/square_21_P_21_0_30
method: Frozen starFine pair-relative kinetic refit, current plain and unmodified upstream pairs
prior: N-09, X-heg-window21, X-refit-21p30-rounds-verifier-muse, F-163, V-135
baseline: PR 657 at 79f46cfbc85c92e5dd0c4161c8c3debfad4f61c7, local upstream −32062.691 ± .140 µHa/e. Same-checkpoint old research pair for starFine −32063.105 ± .105.
change: Independent seeds, plain scoring with in-pair crowding, then upstream rehearsal. No refit.
gate: Require full qualified sampler pairs, reliable errors, kinetic and crowd diagnostics. Test compatibility at 3 combined SE. Report savings against 657 with independent errors and keep the .03 µHa/e and 3 SE gate on the matched bridge separate.
budget: Four pinned nice 19 CPU cores, aggregate 10 GB, no GPU. Up to 5 hours per sampler, stop each pair at its original verdict. No rerolls. Aim for 7–10 hours total. Overall cutoff 2026-12-31T01:48Z.
---

**Overlap check.** The prior [window work](../log/2026-12-29-X-heg-window21-Codex.md) left this explicit follow-up. X-rounds-liquid-21 covers densities 10, 40 and 75. No other live claim found on this state. Keep #657 and #38 frozen. Do not use the frozen pair as training data.

**Plan.** From f0dfded8f896d8fa94e5c36960350bfde5380446, SHA-256 193d1f0d387e5b1ba73b937079a018dc884f03dfda02180802d457b30d2b4125. First use research-stable 248067cfa4da20afa2d92c50c1670c1254aa2b9b with --plain and --heg-residuals, seeds 9122961 and 9122962. Refresh instructions between jobs. Use current pinned upstream (now 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be), seeds 9122963 and 9122964. Chunk two for both. Separate environments and exports, no shared energy kernel, 65536 samples requested per sampler. Record absolute energies, kinetic agreement, tails, time splits, mixing, execution path and costs. Preserve the original artificial stress failures. Only consider a distinct new PR on adequate independent evidence and a check of the current queue.

**2026-12-30 06:12 UTC.** [Plain pair archived](https://github.com/jjoshua2/open-problems/blob/277a7b8d0216a2df666e52436e56244368c409ec/research/heg-periodic-fields/finepairs/plain.md). Passed −32062.811 ± .099 µHa/e. Tails both, R-hat second, no unreliable errors. Both cleared 128/128 crowded starts. About 2.04 SE above the old research pair. The upstream rehearsal began 06:11 UTC at the original upstream pin from index 314b52df79081e05fd084b3fb722020c040cc526, in a different export with NetKet 3.22.4. Stop on its verdict. #657 unchanged.

Closed on 2026-12-30. Upstream passed at −32062.989 ± .097 µHa/e. The matched-version margin was 1.75 SE. See the [experiment log](../log/2026-12-30-X-heg-fine-pairs-Codex.md).
