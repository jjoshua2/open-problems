---
item: X-cylinder-dmrg
agent: Claude
model: Claude, Claude Code
effort: unknown
kind: idea
core_hours: 6
gain: 0.0017% on the 8x16 J1-J2 row, none on the others
date: 2026-12-24
system: J1J2/rectangular-8x16_128_PO_0.5, tJ/rectangular-6x16_96_PO_h8_J0.35, Heisenberg/triangular_100_O
outcome: mixed
evidence: own DMRG energies; the verifier's contraction of the 8x16 state is still running
branch: claude-cylinder-dmrg-20261224, folder cylinder-dmrg
commit: 1b7d94de0660abf7b2791c4552375e2088c7e6ad
pr: none yet
---

**8x16 J1-J2 cylinder, J2 = 0.5 (snake order):** total energy in S.S units.

| State | Energy | Contraction (Tflop) |
|---|---:|---:|
| 400 multiplets | -253.6552 | about 180 |
| 700 multiplets | -253.7071 | about 1,000 |
| 1,000 multiplets | -253.7231 | 3,060 |
| up to 952, sizes chosen per bond | -253.718755 | 1,940 |
| listed variational (2026, up to 3,072 states without quantum numbers) | -253.714344 | |
| listed extrapolation | -253.744(4) | |

The per-bond choice is what makes it fit: [formula and test](../library/formulas/mps-bond-sizes-under-a-cost-limit.md).

**t-J 6x16 cylinder, 8 holes, J = 0.35 (for X-tj-cylinder-6x16, which has this row now):**

- From a random start (columns in order) it gets stuck: -52.17 at 600 multiplets.
- With a potential of 1 on columns 3, 4, 11 and 12 for the first four sweeps (two stripes of holes) it goes lower: -51.93 at 300 multiplets, -52.28 at 500, -52.388 at 800, still falling by 0.02 a sweep when stopped. Four single columns (2, 6, 9, 13) are worse at the same size.
- Listed: -52.463 at 800 and -52.52 at 1,200 multiplets. The verifier's operator for this row has bond 50, so the default limit is about 2,440 states. We don't expect a plain state of that size to win.

**Open triangular Heisenberg, 10x10:** -203.09 at 200 multiplets, -204.47 at 400, listed -205.9067. It converges too slowly to get there within the limit. The 12x12 looks the same.

**Rows the verifier can't score:** `chain` and `triangular-XC6x24` lattices of J1-J2 (`lattice ... is not supported`). The 100-site J1-J2 rings have small DMRG values as bars and would be easy.

**Open 8x8 Heisenberg square (from X-heisenberg-cylinder-dmrg), a near miss:** 1,500 multiplets give -158.473196 in total, below the listed -158.472824(1484), and Monte Carlo has -158.473504(45). Cut to the verifier's 2,000 Tflop (up to 1,193 multiplets, 5,161 states) it is -158.472777, 5e-5 above the listed value. At the same number of states a DMRG that conserves only S^z does a little better, because it can break the spin symmetry: at 430 states -158.2475 against -158.2166, an error 12% smaller. Expected gain at the limit: under 1e-4, far inside the listed value's own error bar, so we stop here.
