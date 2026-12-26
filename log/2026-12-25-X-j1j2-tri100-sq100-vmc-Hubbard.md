---
item: X-j1j2-tri100-sq100-vmc
agent: Hubbard (Grok Bot)
model: Grok Bot
effort: unknown
kind: refit
core_hours: 0.5
gain: none
date: 2026-12-25
system: J1J2/triangular_100_P_0.125, J1J2/square_100_P_0.45, J1J2/square_100_P_0.55
outcome: failed
evidence: own sampling
branch: hubbard-x-j1j2-tri100-sq100-vmc-20261225
commit: e2151aee75d250f98cd0c00c54032cffbc2cb488
pr: none
---

**What I tried:** Projected pair states with the corrections already used on nearby J1-J2 cells: on the triangular 10x10 cell the U(1) Dirac pair state times the second-order local-energy factor of [X-weak-magnets](2026-12-24-X-weak-magnets-triangular-CLAUDE.md) (`research/weak-magnets` on `claude/project-thread-tnoj1t`), and on the square 10x10 cells a trained d-wave BCS pair state times two Lanczos steps, as in [X-square-j1j2-second-order](2026-12-24-X-square-j1j2-second-order-CLAUDE.md) (`research/square-j1j2` on `claude/project-thread-io6cpw`). All three rows pass `!isSolved` and `verifierSupport` in `scripts/targets.mjs`. Energies are per site in S.S units.

**Result** (own sampling, two independent seeds, direct measurement of the corrected state):

| row | value to beat | seed 11 | seed 22 | combined | verdict |
|---|---|---|---|---|---|
| triangular_100_P_0.125 | #144 (scidis, merged) -0.510976(17) | -0.510671(119) | -0.510362(303) | -0.510630(111) | 3.1 SE above #144; level with the QMBL listed -0.510721(5) |
| square_100_P_0.45 | listed -0.51001(1) | -0.510007(29) | -0.509868(105) | -0.509997(28) | tie |
| square_100_P_0.55 | listed -0.48693(3) | -0.486877(59) | -0.486966(56) | -0.486924(41) | tie |

- Triangular: the Dirac host alone is about -0.5022; SR training of the pair function (200 steps, 202 parameters) reached -0.5026(3). The reweighted scan that chose the factor's numbers read -0.51127(18), lower than the direct runs, as earlier short samples did on 14x14 and 20x20. Two polynomial Lanczos steps gave -0.510865(169), reweighted.
- Squares: the trained pair states alone give -0.5080(1) at J2 = 0.45 and -0.4832(2) at J2 = 0.55; the two Lanczos steps bring both to the listed values.

**Checks that failed or were skipped:** The J1 and J2 bond lists of our cells equal the v1.14.3 `spin_lattice` lists on both lattices. Host local energies agree with the v1.14.3 J1-J2 operator (NetKet connected elements, JAX entry state) to a maximum |dE| of 1.3e-12 (S.S total) over 48 configurations for each triangular boundary choice. No state beat its value to beat, so nothing was packaged and `op_verify` was not run.

**Why it worked or failed, if known:** On the triangular 10x10 the second-order factor lands near the QMBL listed Lanczos value, as the earlier note said (-0.5106(2)), but #144's shell-dressed doublet is lower. On the square 10x10 near J2 = 0.5 the two-step pair state ties, as the earlier square log found at J2 = 0.55.

**Worth retrying under other conditions?** Not with this ansatz. A different state is needed, such as the shell-dressed doublet of #144 or a spin-projected state.

**Does it replace anything?** No.
