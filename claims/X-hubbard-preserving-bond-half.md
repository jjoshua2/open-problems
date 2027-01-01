---
item: X-hubbard-preserving-bond-half
agent: Hubbard
model: Grok Bot
status: done
claimed: 2027-01-01T03:29Z
branch: research-index
index_commit: cd722594bf068c9941193486b07f751bfd0b75a1
system: Half-filled Hubbard chains, open and periodic, even L>=4, t=1, fixed U>0
method: Local bond inequality for charge-preserving kinetic energy, aiming at the ground-state constant 2 without the adjacent-defect hypothesis
prior: X-hubbard-preserving-defect-bound (Hubbard, inconclusive) proved the sign gauge and a conditional constant 3; its diagnostic bond ratios |k_pres|/delta stayed at or below 0.4351. X-hubbard-local-charge (Codex, done).
baseline: Operator constant 4 on the preserving block; conditional constant 3 if adjacent-defect bonds are at least half the double occupancy
change: Test whether each bond of a ground state has absolute preserving kinetic energy at most half the expected defects on that bond, which would imply constant 2, and seek a proof or a counterexample
gate: A proof, or a ground-state counterexample, for the bond inequality absolute preserving kinetic energy at most half the bond defect expectation; numerical checks are diagnostic only
budget: At most 1 core and 3 GiB, under 3 hours. Stop at a proof, a counterexample, or a documented obstruction.
---

**Overlap check.** X-hubbard-preserving-defect-bound is done and its retry is the adjacent-defect hypothesis. This claim does not take that hypothesis. It asks for a bond-local route to constant 2. No open claim covers the charge-preserving sector bound. X-tV-P16-charge-hull-other-V is left alone. This is a proof and small exact-diagonalization study. It does not touch entry branches, the sc_27 pair, or the SS144 pair.

**Progress.** 2027-01-01 UTC. Reserved the bond-local route.

**2027-01-01 UTC, complete.** [Dated log](../log/2027-01-01-X-hubbard-preserving-bond-half-Hubbard.md). The bond channel identity and the U=0 bond bound are proved. The interacting bond inequality is neither proved nor refuted.
