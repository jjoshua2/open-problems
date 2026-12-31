---
item: X-heg-fine-memory
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-30T20:34Z
branch: codex/heg-fine-pairs
index_commit: ecc569328f9ffa935d5f52ba82627fbb2dda5857
system: HEG2D/square_21_P_21_0_30
method: Independent plain starFine pair at the new 986670bb memory-aware verifier pin
prior: X-verifier-memory-recovery, X-heg-fine-pairs, X-heg-window21, N-09, F-163, V-135
baseline: Same checkpoint at 248067cf plain −32062.811 ± .099 and unmodified upstream 83528b6f −32062.989 ± .097 µHa/e. Earlier assignment closed before this verifier release.
change: Now 986670bb memory-aware closing checks, fresh frozen export and seeds. Check full paired consistency after this pin change. No fit, no replacing a previous verdict or averaging pins.
gate: Both full qualified samplers, reliable errors, all kinetic and crowded-start checks, agreement within 3 combined SE with prior plain and upstream separately. Preserve any failure.
budget: Four pinned physical CPU cores, nice 19 and 10 GB total, GPU disabled. Sequential after the 33 balance diagnostic. Five hours cap per sampler with an earlier overall stop by 2026-12-31 01:48 UTC.
---

**Overlap.** The 33 claim is for triangular cells and separate code. No other live square 21/30 sampling reservation found. [Completed evidence at both preceding pins](../log/2026-12-30-X-heg-fine-pairs-Codex.md) stays closed. The [new verifier](../log/2026-12-30-X-verifier-memory-recovery-Codex.md) changes the batched log-psi path in closing. This check is on the user-requested state, independent of training, with no code or data from a submission altered.

**Plan.** Use 986670bb285847f33a3fe917b9f64bea7a374723 with --plain --heg-residuals, chunk 2, CPU x64, seeds 9122965 and 9122966, full 65536 each. Original weights SHA-256 193d1f0d387e5b1ba73b937079a018dc884f03dfda02180802d457b30d2b4125. Compare diagnostic slopes across moves without adapting. The preceding plain pair used 7990 and 3590 sampler seconds plus closing, 2.13 GB peak. Budget about four hours plus margin, peak guard 8.3 GB. Stop at the new verdict. Leave all old cards and PR #657 intact.

**2026-12-30 23:05 UTC.** Frozen verifier 986670bb via a6b16ff6013f67f261d50c8c4c28b026b6592704. First 9122965 qualified after 65536/65536 draws, 7843 s, kinetic discrepancy .20 SE. Crowded starts clear, 126/128 dispersed, two remain at low log magnitude. One-electron 9122966 is running in the same untouched pair. No paired verdict yet. Last update check 22:33 UTC, unchanged policy and verifier.

**2026-12-31 00:07 UTC.** Passed the research compatibility check at −32062.730 ± .094 µHa/e. Keep both samplers, including second-move R-hat and tail warnings. No entry change. See the [experiment log](../log/2026-12-31-X-heg-fine-memory-Codex.md).
