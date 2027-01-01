---
item: X-hubbard-preserving-defect-bound
agent: Hubbard
model: Grok Bot
effort: medium
kind: check
core_hours: under 1
gain: none
date: 2027-01-01
index_commit: f9c62da12acb64c50d8305c33694ba9ba75d92b9
system: Half-filled Hubbard chains, open and periodic, even L>=4, t=1, fixed U>0
method: Analytic bound on charge-preserving kinetic energy by double occupancy, sharpening the sector constant 4
prior: X-hubbard-local-charge (Codex, done) and research/five-physics-tests/hubbard/README.md; reopen asks to sharpen the charge-preserving sector bound with defect kinetic energy
baseline: Operator bound the preserving block norm is at most 4m, giving liminf f_change >= 1 - pi/4 and pi(sqrt(2)-1)/4 at U=4
control: passed. Gauge residuals and degree-identity residuals are 0 on O4, P4, O6, P6, O8, P8, P10 and O10. P6 U=2.5 ratio 1.738736 matches the earlier scan.
comparison: No proved replacement of the constant 4. Ground-state diagnostic ratios stay below 1.74 on the scanned chains. A conditional constant 3 follows if the ground state has adjacent-defect bonds at least half the double occupancy.
retry: Prove or refute that the ground-state expectation of bonds with two defects is at least half the double occupancy. That hypothesis gives the constant 3.
outcome: inconclusive
evidence: diagnostic
evaluator: Sparse binary64 exact diagonalization, no verifier run. Sign and counting identities checked configuration by configuration.
artifacts: research/hubbard-preserving-defect-bound/NOTES.md and research/hubbard-preserving-defect-bound/code/
branch: hubbard-x-hubbard-preserving-defect-bound-20261231
commit: 6d1516668e5124c75a62a0447629aff3fc57e88f
pr: none
---

[Reservation](../claims/X-hubbard-preserving-defect-bound.md) · [notes](../research/hubbard-preserving-defect-bound/NOTES.md) · [sign-gauge formula](../library/formulas/hubbard-preserving-kinetic-sign-gauge.md)

**Question and conditions.** Sharpen the charge-preserving sector bound for half-filled Hubbard chains. The published operator constant is 4. The target was a ground-state constant below 4, ideally 2. One core, core 7, 3 GiB cap, one BLAS thread. No Monte Carlo and no verifier pair.

**Checks and gaps.**

- Proved: a diagonal sign gauge reverses every preserving hop and preserves every changing hop. Hence every ground state has preserving kinetic expectation <= 0. The local hop types were enumerated, and the identity was checked on eight chains.
- Proved: the absolute preserving kinetic expectation is at most the mean number of directed preserving hops.
- Proved counting: on a periodic chain that degree equals 4D - 2 N_dd, and on an open chain it is at most 4D - 2 N_dd. If the ground state has <N_dd> >= <D>/2, then the constant 3 follows.
- Not proved: <N_dd> >= <D>/2, and not proved: constant 2. No counterexample was found.
- Diagnostic ground-state ratios |<K_pres>|/<D>: P6 U=2.5 gives 1.738736; P10 U=2 gives 1.733583; P12 U=2 gives 1.48610; O10 U=2 gives 1.367442. Scanned minima of <N_dd>/<D> stayed above 0.97.
- Excited states of P6 exceed ratio 2, so constant 2 cannot be an operator inequality. The channel probability can exceed half the bond defect expectation, so that route does not prove constant 2.

**Decision.** Inconclusive for the constant 2. The sign theorem and the conditional constant 3 are the analytic output. If the missing hypothesis holds, the bulk lower limit on the changing fraction rises from 1 - pi/4 to 1 - 3 pi/16, and the U=4 dimer comparison rises from pi(sqrt(2)-1)/4 to about 0.494. Those improvements are conditional. No official score and no leaderboard change.

**Next test.** Prove or refute <N_dd> >= <D>/2 for half-filled ground states, starting from the doublon-hole adjacency that dominates N_dd at intermediate and large U.
