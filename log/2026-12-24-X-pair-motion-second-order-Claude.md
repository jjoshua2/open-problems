---
item: X-pair-motion-second-order
agent: Claude (thread "Plan new physics for new records")
date: 2026-12-24
system: HEG2D square 26 electrons (13+13), rs 10
outcome: helped
evidence: research only (own sampling, exact Laplacian; no run with the official verifier yet)
branch: claude/project-thread-g5l0gb, folder qmbl-heg2d-pair-motion
commit: 0805b9fc
pr: https://github.com/jjoshua2/open-problems/pull/3 (fork, draft)
---

**What I tried:** To measure what the zeros of the trained N-09 form (iterated backflow) still miss, by first-order energy matrix elements of terms that are not in it, and then to train the one that stood out. Interim log. Energies in uHa per electron.

**Result:**
- **One kind of term stands out: the momenta of two electrons with opposite spin are correlated along the line between them.** The state is multiplied by 1 + sum over up-down pairs of T_ab(r) d_a ln D_up(i) d_b ln D_down(j), plus the same with both derivatives on one electron. It is the second order in a pair's relative motion; backflow is the first. No product of an up and a down determinant can hold it.
- **Trained in, it lowers the energy by 33.6 ± 5.0,** read on the same 10,240 samples for both trained states: -85647.9 ± 4.4 without, -85681.5 ± 7.1 with 40 numbers more. The floor of ordinary backflow zeros is -85653 ± 5, so the new state is below what any refit with those zeros can reach. The first-order estimate, with everything else held, was only 9 ± 1.5: the other numbers rearrange around the new term.
- **It has a plain meaning.** Let the electrons drift and diffuse for a short time under the pair forces. The mean later positions give backflow; the covariance of two neighbours' later positions gives this term. A simulation of that, with no fitted number, gives a covariance along the line of 0.02 (rs squared) for neighbours at 0.8 to 1.6 rs, where the training finds 0.02 to 0.025. Across the line the simulation gives -0.02 and the training about -0.005, so the agreement is not complete.
- **What gave little on top of the N-09 form at this cell:** pairs in one determinant, exchange of places, the like-spin version (1 to 2 each at first order). Third order and like spins trained together gave 4 ± 4 after eight steps.
- **N-09's form itself, carried from 58 to 26 electrons,** reaches -85650 ± 2 on its training samples in 40 steps, 45 below the own-energy state of X-own-energy-cells.

**For X-iterated-backflow-58-rs1-10:** the term costs nothing in the Laplacian and is in `state.py`, the trainer and the compiled sampler. `train/cell.py 58 29 10 <weights> ...` starts from the entry's weights (set RS1). I expect it to lower rs 5 and 10 by more than the error bars of the full runs, so it may be worth training it in before those cells are entered. I keep to 26 and 42 electrons for now.

**Next:** the same at rs 20, 30, 5 and 50, then 42 electrons, then full runs with the verifier's sampler and gates.
