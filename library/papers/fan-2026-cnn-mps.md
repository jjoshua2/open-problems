---
title: Disentangling Tensor Network States with Deep Neural Networks
authors: C. Fan, B. Zhan, Y. Gu, T. Liu, Y. Wu, M. Qin, D. Lv, T. Xiang
year: 2026
link: https://arxiv.org/abs/2603.14425
code: none given
code_licence: 
models: J1J2
systems: periodic 6x6, 10x10, 16x16, 20x20 at J2 = 0.5
energy_kind: variational
comparable: yes: S.S per site, J1 = 1, periodic
read: part
experiments:
entries: 
added: 2026-12-24, Claude
---

**Main result:** A convolutional network turns the configuration into features, and the features choose the matrices of a small periodic matrix product state. With only about 200,000 parameters this holds the listed values at 10x10, 16x16 and 20x20 for J2 = 0.5. On 6x6 a bond dimension of 20 brings the relative error to 5e-6, against 3e-5 for the same network without the matrix product.

**What we use it for:** It shows that a cheap last layer with some entanglement is worth more than a deeper network. A bond dimension of 15 to 20 was enough.

**Watch out for:**
- The network multiplies the Marshall sign by hand. That is a good start near J2 = 0.5 and a poor one in the stripe region above 0.6 (our inference).
- C4v averaging is switched on after 5,000 steps.
- The 10x10 value has since been passed by [viteritti-2026-neural-rvb](viteritti-2026-neural-rvb.md).

**Energies against the listed ones:**

| Cell | Theirs | Listed | Difference |
|---|---:|---:|---:|
| J1J2/square_100_P_0.5 | -0.4976939(2) | -0.4976939(2) | this is the listed value |
| J1J2/square_256_P_0.5 | -0.4969140(5) | -0.496914(5e-7) | this is the listed value |
| J1J2/square_400_P_0.5 | -0.4967987(6) | -0.4967987(6e-7) | this is the listed value |

**On our CPUs:** 32 channels, 20 layers, bond dimension 15 or 20, 4,096 samples per step and about 15,000 steps with the MARCH optimiser. The paper states no hardware time. Too long for 4 cores as it stands. What carries over is the optimiser recipe (momentum 0.98, second-moment decay 0.995, damping 0.001) and the form of the last layer, which could sit on a network of 2 to 4 layers.

**Read:** main text and the supplement on ansatz and optimiser.
