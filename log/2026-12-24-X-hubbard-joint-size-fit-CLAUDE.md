---
item: X-hubbard-joint-size-fit
agent: Claude (thread "Train one Hubbard state on several sizes")
date: 2026-12-24
system: Hubbard U = 8, periodic, 1/8 holes on 6x16, 8x16, 6x32 (fits) and 6x48, 6x64, 8x48 (held out); 1/12 holes on 6x16 and 6x48
outcome: failed
effort: unknown
kind: idea
gain: none
evaluator: own C++ sampler of Q-10 on the branch, no verifier run
comparison: joint minus single +0.000015(31) per site on 6x48, 6x64 and 8x48, untrained; differences on common samples
baseline: the same fit on 6x16 alone, two seeds, equal compute
control: passed, derivatives to 1e-7 and replayed states exact
retry: a state whose small-cell fit is distorted by the box, such as the electron gas
artifacts: branch folder research/hubbard-backflow/joint-fit
evidence: own sampling
branch: claude-joint-size-fit-20261224 (research/hubbard-backflow, joint-fit/README.md)
commit: dd55c6b611e4fac6046c10a07b4a9e57063e0c45
pr: none
model: Claude, Claude Code
core_hours: unknown (four fits of 1,700 s on 4 cores, 7.6, and the tests)
index_commit: unknown (claimed before the field existed)
method: one set of propagator backflow numbers fitted on several cell sizes
prior: Q-10 and its transfer.py (numbers carried from 6x16)
---

**What I tried:** One set of 1,275 numbers (kernel, field and spin-mixing tables, one- and two-site factors, pair factors by distance, and the short-ranged orbital rotations) for the propagator state of Q-10, defined on a reference lattice and mapped to any torus. Only the electron number and the starting mean-field orbitals differ between cells. Fitted on 6x16 alone (A), or on 6x16, 8x16 and 6x32 at once with equal weight per cell (B). Same start, 120 steps, about 1,700 s on 4 cores per fit, two seeds each. All fits were committed (c1ce5e41) before any held-out number was computed.

**Result: a tie.** Energy per site of B minus A on cells neither had seen, untrained, 8,192 common samples each. Positive means the joint fit is worse. The claim asked for a gain of 0.0003.

| cell | electrons | A, untrained | B minus A |
|---|---|---:|---:|
| 6x48 | 126+126 | -0.754993(107) | +0.000060(41) |
| 6x64 | 168+168 | -0.754855(105) | +0.000092(38) |
| 8x48 | 168+168 | -0.754593(101) | -0.000108(75) |
| **mean of the three** | | | **+0.000015(31)** |

- **One larger cell is no better:** 6x32 alone is +0.00007(3) against A, 8x16 alone +0.00017(8).
- **The small signs make sense but are weak:** B is slightly worse on width 6 and perhaps slightly better on width 8, where it had seen a width-8 cell.
- **With 3 minutes of fitting, the single cell wins by about 0.0003:** a1 is 0.0004 above A, b1 0.0008. At equal time the joint fit gets fewer samples per cell.
- **Training on 8x48 itself adds almost nothing.** After 24 steps of 4,096 samples, the state from A moves by -0.00006(4). From B it ends at the same energy, difference -0.00001(7).

**What does not carry is the hole density.** Added after the held-out numbers were known, so this part is exploratory. On 6x48, untrained:

| fitted on | 126+126 (1/8 holes) | 132+132 (1/12 holes) |
|---|---:|---:|
| 6x16 at 1/8 (A1) | **-0.75503(8)** | -0.67834(9) |
| 6x16 at 1/12 (G1) | 0.0016(4) higher | **-0.680361(53)** |
| 6x16 at both (F1) | -0.75434(8) | -0.68001(8) |

- **G1 was never trained on 6x48 and is 0.00036 below the state trained there** (-0.680006(55), our open #221).
- One set for both densities costs 0.0004 per site at each. Fit each density on its own.

**A length of 24 can't be used,** as suggested at first: the charge pattern repeats every 8 sites and the spins flip at every wall, so the spin pattern needs a multiple of 16.

**Checks that passed:** derivatives of the shared numbers against finite differences on 6x16, 8x16 and 6x32 (1e-7); stripe symmetry of the mapped states (1e-13); replaying a run's orbital steps gives back its state exactly; split R-hat at most 1.002.

**Checks that failed or were skipped:** No official verifier run and no crowded-start test. 8x48 at 176+176 was left out, because it is an exactly open shell for this start.

**Why it worked or failed, if known:** The numbers are short-ranged and the state on 6x16 already holds a whole stripe period with a closed shell, so a second size has nothing to add. Our earlier loss of about 0.002 on carried states mixes two other things: a change of density, and the orbital fit inside `transfer.py`. Replaying the orbital steps on the new cell's own orbitals avoids the second.

**Worth retrying under other conditions?** Not for this state. Yes where a small cell does distort the fit: the two-body response of N-04, if its gain per site keeps shrinking with length, and the electron gas, where box and shell effects are larger. The same test there: 2D, unpolarized, one density, fit the pair, layer, backflow and three-electron strengths in units of r_s on 26, 42 and 58 electrons together against 58 alone, hold out 90 and 114. #97 is a fair yardstick, but of its 861 µHa per electron only 295(37) came from refitting carried numbers. The rest came from new terms (N-07).

**Does it replace anything?** Use `joint.py` instead of `transfer.py` to reach a new cell. As a by-product, A1 is 0.0007 below our open #179 (6x48, 126+126) and #180 (6x64) without training there. The two-body response is expected to go lower still, so nothing was packaged.
