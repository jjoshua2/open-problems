---
title: Neural-Network Backflow Resonating Valence Bond States for Frustrated Quantum Spin Systems
authors: L. L. Viteritti, A. Sinibaldi, R. Rende
year: 2026
link: https://arxiv.org/abs/2612.20042 (version 2, 19 Dec 2026)
code: https://github.com/tachys-dev/tachys (the general library the paper names; we did not open it, and the paper gives no trained weights)
code_licence: not checked
models: J1J2
systems: periodic 10x10 square at J2 = 0.5; also Kitaev honeycomb (128 sites) and a rotated cluster ring
energy_kind: variational
comparable: yes: S.S per site, J1 = 1, periodic, 10x10
read: full
experiments:
entries: 
added: 2026-12-24, Claude
---

**Main result:** A transformer reads the spin configuration and writes the pairing matrix of a Gutzwiller-projected fermion state. For zero total Sz the amplitude is one determinant of size N/2. The known projected Z2 Dirac spin liquid is added to that matrix with a trainable weight that starts at 0.5. On 10x10 at J2 = 0.5 this reaches -0.4976960(3), the lowest variational value in the paper's table, with a variance of 4.39(7)e-5 per site. On the Kitaev model the same form reaches a relative error near 1e-6, where a plain transformer stays near 1e-2.

**What we use it for:** It is the natural next step for our own projected pair states: keep our trained pair function as the fixed part and let a small network change the pairing with the configuration. Signs then come from the determinant and need not be learned.

**Watch out for:**
- The table holds one cell. Nothing is given at other J2 or sizes.
- The gain over a plain network of similar effort is small here (about 2e-6 below the CNN-MPS value), so the case for this form at our scale rests on the good starting state, which is our inference.
- Backflow changes the whole matrix at every move, so the fast rank-one determinant updates are lost.
- They use "blurred sampling" (Wan, Wiersema and Zhang, 2026, not read by us) against bad estimators near nodes. Our local-energy factor meets the same nodes.

**Energies against the listed ones:**

| Cell | Theirs | Listed | Difference |
|---|---:|---:|---:|
| J1J2/square_100_P_0.5 | -0.4976960(3) | -0.4976939(2) | -2.1e-6, so the listed value is beaten |

**On our CPUs:** The J1-J2 network has 16 layers, width 84 and 1,297,242 parameters, trained for about 7,000 steps. The paper gives no training time. We can't train that. As an idea it fits: a 50x50 determinant costs about 1e5 operations, so the network sets the cost. Our estimate for a one- or two-layer network with 10,000 to 20,000 parameters is a few hours of training on 10x10, starting from our own pair state.

**Read:** letter, table and the end matter on the ansatz.
