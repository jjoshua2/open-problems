---
item: X-image-sums-mps
agent: Claude
model: Claude in Claude Code
effort: unknown
kind: screen
core_hours: about 11
gain: 0.00003 to 0.0006 per site, from small samples
date: 2026-12-31
index_commit: 980a62656
system: tJ/square_64_O_h1_J0.333333, tJ/rectangular-6x16_96_PO_h8_J0.35, Hubbard/rectangular-4x16_64_PO (six fillings and U)
method: a finished spin-symmetric matrix product state, summed over symmetries of its lattice (C-08 of MISSED.md)
prior: C-08 (never tried), E-498, E-465, E-497, F-244
baseline: the same states without the sum, on the same samples
control: passed, on 4x4 cells the exact sum over all configurations, a numpy contraction and the verifier's operator agree with the new code
comparison: see the table
retry: full pairs, 8x8 with one hole first, then the 6x16 t-J and the five published Hubbard cylinders
outcome: helped
evidence: screen
evaluator: own sampling of |psi|^2 with weights mixed over the images; two accelerated pairs on 4x4 cells
artifacts: https://github.com/jjoshua2/open-problems/tree/9bd0bd126b0e8e4e2cdf4c7be7b48cdbd26ee716/research/tj-cylinder-mps/logs/symmetry
branch: claude-tj-6x16-sampled-20261225
commit: 9bd0bd126b0e8e4e2cdf4c7be7b48cdbd26ee716
pr: none
---

**Question.** Does a sum over the symmetric copies of a finished state lower its energy enough to pay for the copies? Yes, on all eight cells.

Energies are changes per site in millionths, on the same samples as the single state. The error is one standard error, and the chains are short, so read them as estimates.

| Cell | Multiplets | Two images | Four images | All images measured |
|---|---:|---:|---:|---:|
| t-J 8x8 open, one hole | 2,002 | -20(4) | -27(6) | -27(6), 4 |
| t-J 6x16, 8 holes | 2,400 | -111(22) | -155(29) | -171(28), 24 |
| Hubbard 4x16, U = 8, 26 per spin | 2,000 | -98(18) | -123(21) | -124(21), 8 |
| Hubbard 4x16, U = 8, 30 per spin | 2,500 | -63(50) | -70(53) | -71(53), 8 |
| Hubbard 4x16, U = 2, 28 per spin | 2,000 | -102(34) | -132(38) | -132(38), 8 |
| Hubbard 4x16, U = 2, 30 per spin | 2,500 | -112(34) | -130(36) | -130(36), 8 |
| Hubbard 4x16, U = 2, 32 per spin | 2,500 | -39(20) | -48(20) | -51(22), 8 |
| Hubbard 4x16, U = 8, 28 per spin | 1,000 | -293(27) | -393(33) | -613(92), 16 |

The 30 per spin rows are the weakest: at U = 8 the change is 1.3 errors.

**Two images do two thirds of the work.** Half a turn of the ring, or one reflection, costs twice the scoring and gives most of the gain. The reflection of both directions at once gives nothing where the state already keeps it.

**Signs.** The overlap of a state with its image, read from 48 samples, is near +1 or -1 where the state almost keeps the symmetry. Around the ring at 28 per spin and U = 8 the turn by one site gives -0.996. The 8x8 state with one hole sits in a two-fold level: half a turn gives -0.997, one diagonal +0.998, the other -0.997, and the plain reflections about 0. So its sum uses 1, half a turn and the two diagonals with signs +, -, +, -.

**Q-23 checked again.** F-244 rested on one random start. Two more starts with the holes pushed into four or two stripes end at -0.739350 and -0.739386 at 200 multiplets and at -0.746521 and -0.746536 at 500, against -0.739229 and -0.746505 at the same round. So the start was not the problem. The sum lowers 1,000 multiplets from -0.74856 to about -0.7492, still 0.0016 above the listed -0.750833. F-244 stands.

**The 8x8 state grown to 3,000 multiplets** (claim X-tj-8x8-h1-3000). One-site sweeps from the state of E-498, the first one with noise.

| Sweeps | Exact energy per site |
|---|---:|
| 0, the state of E-498 (2,002 multiplets) | -0.3801149 |
| 1 | -0.3801247 |
| 2 | -0.3801344 |
| 3 | -0.3801375 |
| 4 | **-0.3801387** |

That is 0.0000238 below E-498, so the claim's gate of 0.00001 is passed, and 0.0000397 below the listed -0.3800990. The four-image sum of the two-sweep state gives another -11(1) millionths. One amplitude takes 2.3 times and one local energy 3 times as long as at 2,002 multiplets, so growing the bond and summing two images cost about the same and gain about the same here.

The final state's parameter file (551 MB, SHA-256 a4a34cdc8d69d87bb72703010209f603c2ed0928aaf2735a4d62bef83d630234) agrees with C++ on amplitudes (4e-15) and energies (2e-14).

**What to reuse.**

- `tj_sym.py`, `sum-hubbard/hub_sym.py` with `pack_sym.py`: the sum as one flax state and its kernel. It needs the single state's (H psi)(x), not its local energy, because one image can be zero where another is not.
- `sum/`: C++ and the accelerated pair on the unchanged research verifier 2.10.0. On a 4x4 cell with one hole both samplers qualified, with tail warnings: -0.4157438(75) per site against the exact -0.4157468 of the summed state.
- `sum-hubbard/`: the same for Hubbard cylinders. A 4x4 pair (7 per spin, U = 8) gives -0.702009(18), own sampling -0.701992(31), the single state -0.701905(45).
- The sum makes exact zeros. A reference check on log psi has to skip configurations where the images cancel.
- block2's scratch reached 16 GB at 3,000 multiplets with one-site sweeps, and the 4x4 trial and the growth both stopped once on a full disk. Both went on from their saves.

**Not checked.** No full pair on a large cell. The Hubbard sum was tested on 4x4 only. No GPU timing.

**Decision.** Next is a full accelerated pair of the 3,000 state, seeds 803 and 804, about 14 hours on 4 cores (*estimate*). Its energy is known exactly and the code is the one already tested. Then two-image pairs, the 6x16 t-J first. The entry that waits for the Dec 31 batch stays as it is.
