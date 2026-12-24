---
title: A simple linear algebra identity to optimize Large-Scale Neural Network Quantum States, with the published 10x10 network
authors: R. Rende, L. L. Viteritti, L. Bardone, F. Becca, S. Goldt
year: 2024
link: https://doi.org/10.1038/s42005-024-01732-4 (read as https://arxiv.org/abs/2310.05715)
code: https://huggingface.co/nqs-models/j1j2_square_10x10_05 (trained weights, model code and thermalised samples)
code_licence: Apache-2.0
models: J1J2
systems: periodic 10x10 at J2 = 0.5
energy_kind: variational
comparable: yes: S.S per site, J1 = 1, periodic
read: part
experiments:
entries: 
added: 2026-12-24, Claude
---

**Main result:** The paper solves the stochastic reconfiguration step in the space of samples, so the cost follows the number of samples and not of parameters. Its own value is -0.497634(1) with 267,720 parameters. The model page holds a better, later network with 434,760 parameters: -0.497505103 plain, -0.49760546 with all translations and -0.497676335 with point group and spin flip as well.

**What we use it for:** A trained state under an open licence, in a cell on our list, that we had not filed. Each of the three versions has its own branch on the page, so load the branch you quote.

**Watch out for:**
- By itself even the best version is 1.8e-5 above the listed value.
- An entry built on these weights must name the authors as the source of the state.
- The example on the page uses a repository name without the "_05" ending. No Marshall sign is applied.
- The energies on the card have no error bars.

**Energies against the listed ones:**

| Cell | Theirs | Listed | Difference |
|---|---:|---:|---:|
| J1J2/square_100_P_0.5 | -0.497676335 (card), -0.497634(1) (paper) | -0.4976939(2) | +1.8e-5 and +6.0e-5, both above |

**On our CPUs:** Training took 40 A100 cards for about four days. Evaluating is possible: 8 layers, width 72, 25 patches, about 2e7 operations for one plain amplitude (our count) and 64 times that with every symmetry. Our estimate for a local-energy factor on the fully averaged state is -0.49770, from the 62% share in [chen-2024-minsr](chen-2024-minsr.md). That would pass, but by about 6e-6, which needs an error bar near 2e-6 and is out of reach for 4 cores. Use this network to test the code path, not for an entry.

**Read:** abstract, energy table and method of the paper; the model card and network code in full; the weights were not run.
