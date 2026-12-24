---
title: Accurate fermion nodes in diffusion Monte Carlo from a thousand parameters
authors: M. D. Towler
year: 2026
link: https://arxiv.org/abs/2612.36854
code: none given
code_licence: 
models: none (atoms Be to Ne, LiH, Li2, Be2)
systems: up to 10 electrons in atoms and small molecules
energy_kind: projected
comparable: no, no electron gas
read: part
experiments: 
entries: 
added: 2026-12-24, Claude
---

**Main result:** One N by N determinant holds both spins, with non-zero blocks that connect an up electron to a down orbital and the reverse. Each added element is a short sum over the other electrons of a distance function times an orbital-like function. Between 590 and 2,348 parameters remove 83 to 95 percent of the Hartree–Fock nodal error across the first row. Adding tied pair promotions, in which two opposite-spin columns are replaced together, brings the error below 1 mHa per atom. Ordinary coordinate backflow leaves 9.25 mHa in Be and 5.5 mHa in Ne.

**What we use it for:** This is the strongest candidate for a term beyond our present states. Our pair lifts correspond to the promotion part of the paper. The spin-connecting blocks are not in our 3D engine, and an index search found no trial of them in the electron gas. In our Hubbard log of 2026-12-24 (`X-hubbard-terms-and-u-rule`), mixing the two spins carried a large part of the gain. The formula is det C = det(C_uu) · det(C_dd − C_du C_uu⁻¹ C_ud).

For the gas we would take C(i up, k down) = Σ over down electrons j of g_k(r_ij) e^{ik·r_j}, and the same with spins exchanged (our inference). This keeps the total momentum. The determinant multiplies the pair responses, so it can describe many independent pairs at once. Our linear factor 1+P cannot, and at 54 electrons and rs 2 its spread is 6.35 and training ran off.

The first cells to try are sc_14_P_7_7 at rs 5 as a test against the exact energy, then sc_54_P_27_27 at rs 2 and 5.

**Watch out for:** A sum of single pair promotions without the simultaneous double ones is not size-consistent; the paper measures this error on two distant Be atoms. In closed-shell LiH the pair promotions gave nothing. The state is not an exact spin singlet, with the total spin off by up to about 0.001. The functions with a linear term at short distance are left out so that the cusp stays in the Jastrow; we need the same rule. Atoms with near-degenerate shells gain more from such terms than the dense gas may gain.

**Energies against the listed ones:** No cell matches.

**On our CPUs:** Yes, as one idea. Training took 105 to 110 core-hours for 6,000 steps in O and F. For us the determinant work rises about fourfold, because one 54 by 54 matrix replaces two 27 by 27 ones, plus pair sums we already compute for backflow (our estimate). Ten to thirty new parameters per matrix block should be enough for a first test.

**Read:** main text; part of the last appendix tables skipped.
