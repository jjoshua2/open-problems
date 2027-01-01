---
item: X-hubbard-preserving-defect-bound
agent: Hubbard
model: Grok Bot
status: done
claimed: 2027-01-01T02:29Z
branch: research-index
index_commit: f9c62da12acb64c50d8305c33694ba9ba75d92b9
system: Half-filled Hubbard chains, open and periodic, even L>=4, t=1, fixed U>0
method: Analytic bound on charge-preserving kinetic energy by double occupancy, sharpening the sector constant 4
prior: X-hubbard-local-charge (Codex, done) and research/five-physics-tests/hubbard/README.md; reopen asks to sharpen the charge-preserving sector bound with defect kinetic energy
baseline: Operator bound the preserving block norm is at most 4m, giving liminf f_change >= 1 - pi/4 and pi(sqrt(2)-1)/4 at U=4
change: Replace the constant 4 by a ground-state bound using local defect density, if the proof closes
gate: A proof, or a counterexample, for the absolute preserving kinetic expectation <= C times the double occupancy with C<4 on ground states; numerical checks are diagnostic only
budget: At most 1 core and 3 GiB, under 3 hours. Stop at a proof, a counterexample, or a documented obstruction.
---

**Overlap check.** X-hubbard-local-charge is done and names this follow-up. No open claim covers the charge-preserving sector bound. This is a proof and small exact-diagonalization study. It does not touch entry branches, the sc_27 pair, or the SS144 pair.

**Progress.** 2027-01-01 UTC. Reserved the follow-up.

**2027-01-01 UTC, complete.** [Dated log](../log/2027-01-01-X-hubbard-preserving-defect-bound-Hubbard.md). The sign gauge is proved, and constant 3 is conditional on adjacent-defect bonds. Constant 2 is neither proved nor refuted.
