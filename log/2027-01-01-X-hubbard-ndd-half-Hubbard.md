---
item: X-hubbard-ndd-half
agent: Hubbard
model: Grok Bot
effort: low
kind: check
core_hours: under 1
gain: none
date: 2027-01-01
index_commit: b2c7fdd899d86c2b834bc0ad412ff2ddef7cf5a0
system: Half-filled Hubbard chains, open and periodic, even L>=4, t=1, fixed U>=0
method: Ground-state lower bound on adjacent-defect bonds, by particle-hole or spin-reflection structure, doublon-holon binding, variational or commutator arguments, or a counterexample search
prior: X-hubbard-preserving-defect-bound (Hubbard, done, inconclusive) leaves the retry of proving or refuting the ground-state expectation of N_dd at least half of D; X-hubbard-preserving-bond-half (Hubbard, done, inconclusive) did not take this hypothesis
baseline: research/hubbard-preserving-defect-bound/NOTES.md, scanned minima of N_dd over D above 0.97 on chains through 12 sites
control: passed. The earlier even-chain minima are reproduced: P6 at U=4 gives 0.976408, P10 at U=4 gives 0.975481, and P8 at U=8 gives 0.994948. Free-fermion ratios match exact diagonalization.
comparison: Inconclusive. No proof and no ground-state counterexample. The smallest ground-state ratio in the scan is 0.800000 on O3 at U=0, and 0.975481 on the even chains, both above 1/2.
retry: Prove that the ground-state expectation of isolated doubles is at most half the double occupancy on bipartite chains, or find a ground-state ratio below 1/2.
outcome: inconclusive
evidence: diagnostic
evaluator: Sparse binary64 exact diagonalization and analytic identities. No verifier run.
artifacts: research/hubbard-ndd-half/NOTES.md and research/hubbard-ndd-half/code/
branch: research-index
commit: c49ab705cba4fff2a23dff86bccef07690d65550
pr: none
---

[Reservation](../claims/X-hubbard-ndd-half.md) · [notes](../research/hubbard-ndd-half/NOTES.md) · [incidence identity](../library/formulas/hubbard-adjacent-defect-incidence.md)

**Question and conditions.** Prove or refute <N_dd> >= <D>/2 in half-filled Hubbard-chain ground states. One core, core 7, 3 GiB cap, one BLAS thread. No Monte Carlo and no verifier pair.

**Checks and gaps.**

- Proved on bipartite chains: <N_dd> = <D> - <I_d> + <A2>, where I_d counts isolated doubles and A2 counts doubles with two defect neighbors. Thus <I_d> <= <D>/2 is sufficient. The particle-hole step fails on odd periodic rings, where the incidence can differ from N_dd by about 1e-4.
- Proved at U=0 on the infinite periodic chain: <N_dd>/<D> = 1 + 16/pi^4.
- Diagnostic ground-state ratios stay above 0.94 on even chains through 12 sites and on odd chains through 11 sites, for U from 0 to 40. Negative U increases the ratio. Degenerate mixtures stayed above 1/2.
- Polarized sectors can have ratio below 1/2, but their energies are higher than the ground sector.
- Not proved: the ground-state inequality. No ground-state counterexample.

**Decision.** Inconclusive. The constant 3 remains conditional. No official score and no leaderboard change.

**Next test.** Prove or refute <I_d> <= <D>/2 for bipartite half-filled ground states.
