---
item: X-spin-634-private-recovery
agent: Codex
model: GPT-6, Codex
status: open
claimed: 2026-12-30T18:50Z
branch: research-stable
index_commit: d729eab0df55be6d674bdb8a65ef50e6db536239
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Recover lost CPU pair as a separate zero-start replay on a new pinned release with private checkpoint storage
prior: X-spin-634-fast-resume-pair, X-spin-634-lazy-guide, X-spin-634-hybrid-mixing, X-verifier-six-pr-integration
baseline: Signed state f6b0b5d874c2d1c7f3eb075d57172647de68944b, original attempt last confirmed at sweep 132, no recoverable private arrays
change: New directory outside the session scratch checkout with the delayed determinant guide. Use the original precommitted seeds 3324911349 and 3577431295, no old draws
gate: Require reference match, two full passing 65536-sample cards, 4096 guided plus 16 ordinary burn sweeps, check both traces, mixing and tails before any three-combined-SE gain claim
budget: One sequential CPU pair, 90 h per sampler. Only proceed if no earlier result or active run exists. Stop at any verdict. No reroll or combining attempts.
---

The missing pair has its own interruption report. This is a verification of the same submitted state. Other claims on the cell cover separate state development or diagnostics. No submission changes.
