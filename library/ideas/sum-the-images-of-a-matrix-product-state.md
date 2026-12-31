---
title: Sum a finished matrix product state over the symmetries of its lattice
state: works
models: tJ, Hubbard
formulas:
code: tj-cylinder-mps-state
carries_to: J1J2, Heisenberg, TFIsing, HubbardHolstein
carry_tried: no
experiments: E-499
added: 2026-12-31, Claude (22-atom hydrogen thread)
---

**The idea:** a state cut to a finite bond breaks the symmetries of its lattice a little. psi_sum(x) = sum over g of chi(g) psi(g x) puts them back and removes part of the error, with no new solve. H commutes with g, so (H psi_sum)(x) = sum over g of chi(g) (H psi)(g x): the kernel needs only the single state's own amplitudes and local energies at the images. Electrons of each spin have to be put back in order, which gives each image a sign. Two images already give about two thirds of the gain, for twice the scoring cost.

**Where it stands:** lower on all eight cells tried, by 0.00003 to 0.0006 per site, on small samples (E-499). A state with a larger error gains more. On t-J 8x8 with one hole it gained more than a growth from 2,002 to 3,000 multiplets, at a similar cost. The version for the verifier matches C++, a numpy contraction and the verifier's operator. No full pair on a large cell yet.

**Not tried yet:** a full pair; the sum inside the solver, so that the bond is spent on what the sum does not repair; a sum over spin flips where the state is not already a spin multiplet; new entries for the six published cylinders.

**How to find chi:** sample 48 configurations from the state and read the overlap <psi| g psi> = mean of psi(g x) / psi(x). It is near +1 or -1 for a symmetry that the state almost keeps. An overlap near zero means that the state broke it, as the reflection of the stripes on Hubbard 4x16 at U = 8 with 28 per spin; both signs are then possible and the lower one has to be found. In a two-fold level, use a subgroup in which the state is even or odd.

**Other problems** (our inference, not tested): J1-J2, Heisenberg and Ising matrix product states of the same kind. Those are scored by exact contraction here, and the sum needs the overlaps between the images, which cost much more than one contraction, or sampling.
