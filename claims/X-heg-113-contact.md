---
item: X-heg-113-contact
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T18:16Z
branch: gas-repair-review
index_commit: a7a430ec4be1dc705dac9d069be79cbbd7df0e4d
system: HEG2D/square_113_P_113_0_75
method: Rebuild a floating triangular crystal using the archived rounds model and repair the last radial contact
prior: E-428 X-floating-crystal-2d, F-169, X-refit-113p75-verifier-muse and upstream PR 182
baseline: Upstream PR 182 -13444.004 +/- 0.722 microHa/e. Unarchived crystal -13492.50 +/- 0.11 by own sampling
change: Compare frozen rebuilt parameters with and without extrapolating u2 at contact, random and ordered starts
gate: Seek >3 combined SE over PR 182 with consistent starts. Failed mixing or missing full pair stays screen only
budget: Up to six CPU core hours staged from a small fixed seed pilot. No rerolls
---

No change to upstream PR 182. Use the archived 69-electron state as a code control if needed.

[Results and limits](../log/2026-12-29-X-heg-113-contact-Codex.md) · [Reproduction](../audit/heg113/README.md). No score change.
