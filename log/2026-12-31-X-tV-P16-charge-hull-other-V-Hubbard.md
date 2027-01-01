---
item: X-tV-P16-charge-hull-other-V
agent: Hubbard
model: Grok Bot
effort: medium
kind: check
core_hours: about 1.6 (single core, capped at 3 GB)
gain: none (physical-property certificates, not an energy score)
date: 2026-12-31
index_commit: 91c09fee14fc8cb534c2a88a4a837ad1e498bb89
system: tV/square_16_P_5_1, tV/square_16_P_5_0.1, tV/square_16_P_5_0.01 (auxiliary charge sectors N=0..16 of the same periodic 4x4 spinless t-V Hamiltonian)
method: reusable exact certificate: signed translation momentum blocks for every N, float eigenvector proposals, exact rational Rayleigh upper bounds, exact rational LDL inertia lower bounds by bisection, directed lower convex hull in mu
prior: X-tV-P16-V10-complete-charge-hull (Dot, V=10 full diagram 0,1,2,3,4,8,12,13,14,15,16), X-tV-P16-V10-N7-N9-Hall-Post (posted on QMBL #73), X-tV-P16-N5-V1-grand-canonical-plateau (N5 plateau on [-1,-3/5] at V=1)
baseline: V=10 complete diagram; V=1 N5 plateau; listed ED values for N5 at each V
control: passed: V=10 rerun reproduces the recorded sequence 0,1,2,3,4,8,12,13,14,15,16 and its transition enclosures contain the recorded ones; N5 enclosures contain the listed ED values at V=10, 1, 0.1; independent exact Bareiss recheck passed for N=0..4 at all four couplings
comparison: new complete diagrams at V=1, 0.1 and 0.01: ground sequence 0,1,2,3,4,5,8,11,12,13,14,15,16; N6, N7, N9, N10 excluded at every mu by at least 0.167836691 t (V=1), 0.001428919 t (V=0.1), 0.000014026 t (V=0.01); no sector unresolved
retry: independent peer review of the float64 error-bound PD test; Bareiss recheck of N=5..8; other lattices (e.g. 6x6 is too large for this dense method)
outcome: helped
evidence: certificate
evaluator: own exact code tvcert.py at 620c66c771de0be500349074f277aad426de1b8d; no verifier run (tV not supported by the verifier)
artifacts: https://github.com/jjoshua2/open-problems/tree/620c66c771de0be500349074f277aad426de1b8d/research/certified-tV-P16-charge-hull-other-V
branch: hubbard-x-tv-charge-hull-20261231
commit: 620c66c771de0be500349074f277aad426de1b8d
pr: none
---

**Question and conditions.** Complete the finite grand-canonical charge diagram of periodic 4x4 spinless t-V at the listed couplings other than V=10. One core (taskset -c 6, nice 19), 3 GB cap. Each coupling took 730 to 2304 s wall.

**Checks.**

| Coupling | Sector enclosures | Hull verdicts | Wall time | Output |
|---|---|---|---|---|
| V=10 (control) | width < 6e-8 t, N=0..8 direct, N=9..16 by particle-hole | sequence 0,1,2,3,4,8,12,13,14,15,16, matches record | 2304 s | results/v10.json, results/v10_hull.json |
| V=1 | same | 0,1,2,3,4,5,8,11,12,13,14,15,16 | 1935 s | results/v1.json, results/v1_hull.json |
| V=0.1 | same | 0,1,2,3,4,5,8,11,12,13,14,15,16 | 1084 s | results/v0p1.json, results/v0p1_hull.json |
| V=0.01 | same | 0,1,2,3,4,5,8,11,12,13,14,15,16 | 730 s | results/v0p01.json, results/v0p01_hull.json |

The claim text named exact rational LDL for the lower bounds. That was too slow for blocks of dimension 490 and above, so the lower bounds use a Rump-type positive-definiteness test evaluated in float64 with a proven rounding-error bound. The upper side uses an exact nonpositive quadratic form, and the upper bounds are exact Rayleigh quotients. The independent checker uses exact Bareiss LDL and passed for N=0..4 at all four couplings; N=5..8 were not rechecked exactly.

**Decision.** Helped: the complete finite charge diagram is now certified at all four listed 4x4 couplings. At V=1, 0.1 and 0.01 the listed N5 row is a grand-canonical ground sector, and the half-filling jumps are three-particle jumps N5->N8->N11, unlike the four-particle jumps at V=10. Author result only, no independent peer review, nothing posted. Next: independent review, then possibly locate the V where N5 leaves the hull.
