---
item: X-heg-split-replay
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-31T01:43Z
branch: codex/heg-dilation33
index_commit: 50c79f23b9369fbfb2767305c7a03f8a8ba924a5
system: HEG2D polarized triangular research torus N128 rs33 twists 10 and 11
method: Replay audit for 1024 and 4096 cycle signed chain splits
prior: X-heg-sharedC128, X-heg-shared128, Q-06
baseline: b3dec7d020772a2b74bc420965b907f93b491108, crystal deletion diagnostic only accepts 1024 rows per chain. The repeat runner schedules 4096.
change: Add automatic long split check in disposable export, validate short and long input sizes, preserve original replay hashes.
gate: Original compact replay unchanged, recover all published half sums and flags at 1024. Synthetic 4096 fixture with known halves, reject truncation. No new physics estimates.
budget: Under 4 min wall on 16,18,20,26 nice 19 CPU only under 10GB. Stop by 01:48 UTC Dec 31. No sampler or verifier.
---

Follow-up to the C11 mixing warnings only. No open overlapping claim found.

**2026-12-31.** Completed. Both lengths passed the arithmetic checks. The longer production comparison remains open. See the [experiment log](../log/2026-12-31-X-heg-split-replay-Codex.md).
