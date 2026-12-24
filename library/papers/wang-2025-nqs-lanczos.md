---
title: Generalized Lanczos method for systematic optimization of neural-network quantum states
authors: Jia-Qi Wang, Rong-Qiang He, Zhong-Yi Lu
year: 2025
link: https://arxiv.org/abs/2502.01264
code: https://github.com/QTMEC-RUC/nqs-lanczos (promised on publication, not opened)
code_licence: not checked
models: J1J2, Heisenberg
systems: square 6x6 and 10x10 periodic, J2 = 0 to 0.6
energy_kind: variational
comparable: yes for 10x10 at J2 = 0.5 and 0.55, per site in units of J1
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** Each Lanczos vector is learned by its own small network with supervised training, instead of being computed by applying H again and again. The Hamiltonian is then solved in the small space spanned by the trained networks, whose overlaps are measured by Monte Carlo. A last variational run trains the sum directly. Cost grows linearly with the number of vectors. On 6x6 at J2 = 0.5 the energy goes from -0.502184 to -0.503049 after two vectors and -0.503178 after the final training; the exact value is -0.503810. At J2 = 0.6 it goes from -0.482273 to -0.487125 to -0.488799, exact -0.493239.

**What we use it for:** The idea of storing H psi as a second trained state. Our Lanczos step on Hubbard gains energy but is too slow for the verifier, because log psi then needs the local energy at every point. A learned vector would need only one more state evaluation (our inference, not tested).

**Watch out for:** The gain shrinks with size: on 10x10 at J2 = 0.5 two vectors give 0.00044 per site. The learned vector gets the sign right only about 90% of the time on 10x10 (91.2% and 89.6% in the two cases given). The starting networks are weak, so the percentages do not carry over to a strong state.

**Energies against the listed ones:**

| Cell | Theirs | Listed | Theirs minus listed |
|---|---|---|---|
| J1J2/square_100_P_0.5 | -0.496102 | -0.4976939 | +0.00159 (worse) |
| J1J2/square_100_P_0.55 | -0.484811 | -0.48693 | +0.00212 (worse) |

**On our CPUs:** about 6,600 parameters per network, trained on one RTX 3090. Small enough for us, but useful as an idea and not as a state.

**Read:** main text; not the reference list.
