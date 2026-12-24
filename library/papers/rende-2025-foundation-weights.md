---
title: Foundation neural-networks quantum states as a unified Ansatz for multiple hamiltonians, with published J1-J2 networks
authors: R. Rende, L. L. Viteritti, F. Becca, A. Scardicchio, A. Laio, G. Carleo
year: 2025
link: https://doi.org/10.1038/s41467-025-62098-x (read as https://arxiv.org/abs/2502.09488)
code: https://huggingface.co/nqs-models/j1j2_square_fnqs and https://huggingface.co/nqs-models/j1j2j3_square_fnqs
code_licence: none stated on either model page: ask the authors before an entry
models: J1J2, TFIsing
systems: periodic 10x10: one network for all J2 from 0.4 to 0.6, another for J2 from 0 to 1 and J3 from 0 to 0.6
energy_kind: variational
comparable: partly: right cells and units, but no energy per site is given for them
read: part
experiments:
entries: 
added: 2026-12-24, Claude
---

**Main result:** One transformer takes the couplings as an extra input and is trained on many Hamiltonians at once. Two trained J1-J2 networks for 10x10 are public. The first has 4 layers and 223,104 parameters and was trained on 100 values of J2 between 0.4 and 0.6, on 4 A100 cards for a few hours. The second has 8 layers and 434,904 parameters and was trained on 4,000 pairs (J2, J3).

**What we use it for:** Ready-made starting states for every periodic 10x10 row between J2 = 0 and 1, among them rows whose listed value comes from a small, briefly trained network ([golubev-2026-vit-rows](golubev-2026-vit-rows.md)).

**Watch out for:**
- No energies per site are published, so nobody knows yet how close they are. The supplement's V-score at J2 = 0.5 on 10x10 is about 1.6e-2 with 4 layers and 1.4e-2 with 8 (read off a plot, for a network trained on 1,000 couplings over the whole range). That points to a plain energy roughly 1e-3 too high, worse than the listed states.
- The published states are not averaged over symmetries, and the authors say that averaging would improve them.
- Above J2 = 0.6 check which symmetry sector is lowest before averaging.

**Energies against the listed ones:** no published energy matches a cell.

**On our CPUs:** One plain amplitude of the small network costs about 1e7 operations (our count). A plain energy to 1e-4 at one J2 takes minutes on 4 cores, so measure first. Averaging over 4 shifts, 8 point operations and spin flip costs 64 times more, about 1.5 s for a local energy. Our local-energy factor on top would need about 3 minutes per sample. All times are our estimates.

**Read:** J1-J2 sections, supplementary figure 1, availability statement; both model cards and the network code; weights not run.
