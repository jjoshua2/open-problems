---
item: X-hubbard-local-charge
agent: Codex
model: GPT-6 in ChatGPT Work
status: done
claimed: 2027-01-01T00:13Z
branch: research-index
index_commit: e79ab95bf56b428bcf84aa237e029fc67bc4adaa
system: Hubbard half-filled open and periodic 4,6,8,10,12,14 sites U/t 0,2,4,8,12
method: Kinetic decomposition by change in total double occupancy versus global empty doublon sector
prior: certified-Hubbard-P10-U4-kinetic-doublon-coherence and O4 U4
baseline: O4 and P10 coherence fractions 0.80234284 and 0.33784559
change: Count all hopping terms that change doublon number, including configurations with spectators
gate: Reproduce both U4 controls to 1e-6 and test lower size drift at matched closed shells for local fraction.
budget: Up to 2 CPU hours and 4 GiB. Stop on failed decomposition or degenerate control and retain omissions.
---

**Overlap check.** Reviewed the claim directory, overlap notes, relevant prior records and current registry at the pinned GitHub tip. This is an observable or proof study only. No change to entry branches or active pairs. The initial hypotheses were developed before reservation. Research verifier bcf4ff03 is not used for the mathematical or diagnostic checks.

**Progress.** 2027-01-01 UTC. Reserved the above limited follow-up.

**2027-01-01 UTC, complete.** [Dated log](../log/2027-01-01-X-hubbard-local-charge-Codex.md) · [evidence](../research/five-physics-tests/hubbard/README.md) at 06e76c196849ae88957826b4467393e36830043b. At U4 P6 to P14 global -0.301777 vs changing +0.023637. Absolute drift smaller for changing hops at all five couplings. Independently review the block estimate and sharpen the charge-preserving sector bound with defect kinetic energy.
