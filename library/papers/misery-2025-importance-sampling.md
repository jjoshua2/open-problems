---
title: Looking elsewhere: improving variational Monte Carlo gradients by importance sampling
authors: Antoine Misery, Luca Gravina, Alessandro Santini, Filippo Vicentini
year: 2025
link: https://arxiv.org/abs/2507.05352
code: NeuralQXLab, importance sampling nqs (named in the paper, not opened)
code_licence: not checked
models: J1J2, TFIsing, molecules
systems: square J1-J2 6x6; Ising 4x4 quench; small STO-3G molecules
energy_kind: variational
comparable: no, 6x6 J1-J2 is not a listed cell and the errors are shown in figures
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** Samples are drawn from |psi|^alpha instead of |psi|^2, and the averages are reweighted. The power alpha is tuned while training, by small steps that raise the signal-to-noise ratio of the gradient (rate 0.1, at most 0.01 a step). This is free when the log derivatives of all samples are already stored. On 6x6 J1-J2 at J2 = 0.5 the relative error falls by about half a power of ten. At J2 = 0 and J2 = 1 there is almost no gain. On sharply peaked molecular states the authors report about 100 times fewer samples.

**What we use it for:** A small change for training frustrated spin states and states with nodes. With alpha below 2 the walkers visit the neighbourhood of nodes more often, which is where the gradient noise comes from (our inference for fermions).

**Watch out for:** It improves training, not the final score, which the verifier samples from |psi|^2 itself. The reweighting loses effective samples as the cell grows, because the spread of log |psi| grows with the number of sites; alpha must then stay close to 2 (our inference).

**Energies against the listed ones:** no cell matches.

**On our CPUs:** about 10,000 parameters in their spin runs, so the scale fits. Usable as one idea, a few lines in a sampler we own.

**Read:** method and results; not all appendices.
