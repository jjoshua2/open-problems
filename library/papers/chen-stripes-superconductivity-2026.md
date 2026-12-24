---
title: Extreme competition between stripes and superconductivity in the hole-doped Hubbard model
authors: Ao Chen, Runze Chi, Johnnie Gray, Si-Jing Du, Garnet Kin-Lic Chan
year: 2026
link: https://arxiv.org/abs/2610.30321
code: https://github.com/ChenAo-Phys/NeuralHubbard
code_licence: MIT
models: Hubbard
systems: 12x12, 16x16, 24x24, 32x32 and 4x16 periodic square lattice, U = 8, t' = 0 and -0.2, 1/8 holes
energy_kind: variational
comparable: yes, the periodic cells match listed rows
read: part
experiments: Q-13, N-04
entries: 32, 36
added: 2026-12-24, Claude
---

**Main result:** Two families are compared on large periodic cells: a backflow Pfaffian, and a tensor network whose tensors are produced by a neural network (NN-GPEPS). Both are projected onto the mirrors and the spin flip (8 operations) *during* training. The tensor network gives the lower energy wherever I saw both. Per site at t' = -0.2 it gives -0.745833(22) at 12x12, -0.746433(13) at 16x16, -0.746578(9) at 24x24 and -0.746328(6) at 32x32. At t' = 0 it gives -0.760115(11) at 16x16 and -0.759163(5) at 32x32. The physical conclusion is a near tie, within about 0.001 per site, between a nearly uniform d-wave state and stripes with or without pairing.

**What we use it for:** (1) New energies to beat, below. (2) Training through only 8 operations gains 0.0010 to 0.0015: for example 16x16, t' = -0.2 goes from -0.74494 to -0.746433. (3) *The starting order survives training.* On 24x24 a state grown from a 12x12 one stayed nearly uniform and ended 0.0016 above the one grown from a 16x16 stripe state. So a bad start is not repaired by more steps, and several starting orders are worth trying at each new cell. (4) At 12x12 the best singlet sector needs the *odd* sum over the spin flip; a test of the even sum alone would miss it. (5) Their optimiser, stochastic reconfiguration with Adam-type running averages, converged faster than plain stochastic reconfiguration, SPRING and MARCH on their 8x8 test.

**Watch out for:** The weights are public under the MIT licence, but the states were trained in single precision, while our verifier wants log psi repeatable to 1e-8. I did not download the weights. The authors may enter these values themselves.

**Energies against the listed ones:** U = 8, 1/8 holes, periodic.

| cell | theirs | listed | difference |
|---|---|---|---|
| 12x12, t' = -0.2 | -0.745833(22) | -0.74425(1) | -0.0016 |
| 24x24, t' = -0.2 | -0.746578(9) | -0.74585(1) | -0.0007 |
| 32x32, t' = 0 | -0.759163(5) | -0.758727(33) | -0.0004 |
| 16x16, t' = 0 | -0.760115(11) | -0.760115(11), the same result | 0 |
| 16x16, t' = -0.2 | -0.746433(13) | -0.7466(38) | +0.0002, inside the listed error |
| 32x32, t' = -0.2 | -0.746328(6) | -0.7476(37) | +0.0013, inside the listed error |
| 4x16, t' = 0 | -0.766455(14) | -0.766455(14), the same result | 0 |

**On our CPUs:** 2.4 to 10 million parameters, trained on up to 1,024 GPUs. Not usable as a whole. Points 2 to 4 cost nothing to copy.

**The optimiser, AdamSR.** It combines the natural-gradient step (SR) with the running averages of Adam. It keeps an average m of past SR steps (weight 0.95) and an average v of their squares (weight 0.995). It then solves the SR problem again in coordinates scaled by v to the power 1/4, only for the part of the target that m does not already explain. The new step is m plus that correction. In the authors' 8x8 Hubbard test it converged faster than SR, SPRING and MARCH. For their neural tensor-network state the other three failed to train well.

**What we use the optimiser for:** A concrete replacement for the plain momentum that diverged in our small-damping Ising runs. Because m enters inside the solve, old steps cannot fight the current samples in the way plain momentum does (our inference).

**Watch out for, optimiser:** It needs two solves a step, so roughly twice the solver cost. The step length is capped by a norm (1 for SR and AdamSR, 0.5 for SPRING and MARCH) which then decays; the cap is part of the method. The settings were chosen for millions of parameters and 8,192 samples. We have a few thousand parameters and more samples than parameters, where the benefit may be much smaller. Local energies are clipped at 5 standard deviations in the gradient only, never in the reported energy.

**The optimiser on our CPUs:** about 30 lines on top of a normal SR solve. Shift 1e-6 or 1e-3 depending on the state, double-precision Cholesky.

**Read:** main text and supplement nearly in full, version 3 of 7 December 2026.
