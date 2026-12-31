---
item: X-fcc274-refit-opposed50
agent: Codex
model: GPT-6, Codex Work
status: open
claimed: 2026-12-31T22:49Z
branch: gas-reverse-and-recovery
index_commit: b6e7c3beaf0595f53f9caaf3bfe1ed4654436353
system: HEG3D/fcc_274_P_137_137_50
method: Independent opposed-start screen of Claude's frozen 86-number spin and pair refit. No entry or plain-state work, distinct from Q-15. No shared starting positions or training
prior: X-rounds-fcc-274-spin-refit provisional -14461.29 +/- 0.48 with mismatched final spin order. X-rounds-fcc-strict-recheck supersedes the old #577 estimate
baseline: Settled parent -14444.50 +/- 0.63, plain -14435.65 +/- 0.17 microHa/e. Refit at bc1ba144, blob 3e36936a. Use strict CPU double 227b728c only
change: Fresh uniform positions and deliberately opposed local spin order, fixed warm-up instead of selecting by agreement. Keep 10 drift, 5 plain, 40 symmetric spin exchanges per block
gate: Require both group energies lower and pooled gain over each baseline above 3 combined errors using larger chain or blocking SE. Group D means over final 20 burn and over production, group energies and time halves must agree within 3 errors. Require strict JAX log and sign parity, kinetic consistency below 3 SE, no failed direct diagnostics. Report split R-hat, no verification or entry
budget: Seeds 274501 through 274504. Four CPU jobs of eight chains, four high and four low per bank. 64 burn then 32 production blocks, 1024 energies. Stop on failed parity, stalled launch or incomplete budget. No pooling with earlier data
---

**2026-12-31 22:50 UTC.** Four [independent banks](https://github.com/jjoshua2/open-problems/actions/runs/53051139435) at `54223b44`, each with four chains per spin arrangement. Preserve the refit digest, every D trace, local energy and starting group. No training or entry changes.
