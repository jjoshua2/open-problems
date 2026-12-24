---
title: Fine-tuning neural network quantum states
authors: Riccardo Rende, Sebastian Goldt, Federico Becca, Luciano Loris Viteritti
year: 2024
link: https://arxiv.org/abs/2403.07795
code: none noted
code_licence: 
models: TFIsing, J1J2
systems: chains of 100 sites; square J1-J2 6x6
energy_kind: variational
comparable: no, chains and 6x6 only
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** A network is trained once, close to a phase transition. For other couplings only the last layer is retrained, 6.6% of the parameters in the Ising case, which is about ten times faster. On the J1-J2 chain the energies stay within about 1e-3 of DMRG for J2 between 0.1 and 0.6.

**What we use it for:** A cheap way to fill a row of couplings from one good state: freeze the costly part, retrain the last linear part. Pretrain at the most critical coupling, not in an ordered phase.

**Watch out for:** An error of 1e-3 is far too large for our listed cells, so this gives a start and not a record. A follow-up by the same group ([2502.09488](https://arxiv.org/abs/2502.09488), read in part) trains one state on many couplings at once with no loss of accuracy on the Ising chain. Its transfer outside the trained range fails: on the J1-J2 square lattice the error rises from about 1e-5 at J2 = 0.1 to 1e-2 at 0.5 and 1e-1 at 0.6.

**Energies against the listed ones:** no cell matches.

**On our CPUs:** about a million parameters in the paper, trained on GPUs. We already move small states between cells and couplings with all parameters free. The new part is freezing most of them, which also lowers the sampling noise that hurt us when we freed every parameter (our inference).

**Read:** method and results; appendices skimmed.
