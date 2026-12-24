---
title: Intrinsic dimension of quantum sampling data from nearest-neighbor Hamming distances
authors: P. S. Golubev, I. A. Iakovlev, V. V. Mazurenko
year: 2026
link: https://arxiv.org/abs/2606.04558 (version 3)
code: none given
code_licence: 
models: J1J2
systems: periodic 6x6, 8x8, 10x10 at fourteen values of J2 from 0 to 1
energy_kind: variational, exact
comparable: yes: S.S per site, J1 = 1, periodic
read: part
experiments:
entries: 
added: 2026-12-24, Claude
---

**Main result:** The paper is about distances between measured bit strings. As a by-product its appendix trains a small transformer on J1-J2 cells, and those energies became the listed values on many 8x8 and 10x10 rows.

**What we use it for:** **These are soft targets.** All cells got the same treatment: 4 layers, about 155,000 parameters, 4,096 samples and 1,500 steps, with no symmetry averaging mentioned. The authors' own 6x6 test shows how much that misses.

| J2 | 6x6 miss per site, theirs against exact | Listed 10x10 value from this paper |
|---|---:|---:|
| 0.3 | 6e-6 | -0.556912 |
| 0.4 | 2.0e-4 | -0.524361 |
| 0.65 | 2.9e-4 | -0.494672 |
| 0.7 | 1.1e-4 | -0.519035 |
| 0.8 | 7.1e-4 | -0.574130 |
| 0.9 | 1.7e-3 | -0.634170 |

At J2 = 0.5 on 10x10 their network gives -0.496783, which is 9e-4 above the best known.

**Watch out for:**
- The misses are our subtraction. On 10x10 the miss at the same J2 may be larger or smaller.
- No error bars are printed.
- The large misses at 0.8 and 0.9 may come from a stripe direction or sector that the network did not average over (our inference).

**Energies against the listed ones:** six of the listed 10x10 values are this paper's own, as in the table. J2 = 0.1 (-0.631365) and 0.2 (-0.592982) are too. On 8x8 it holds 0.1, 0.2, 0.3, 0.65, 0.7, 0.8, 0.9 and 1 as well.

**On our CPUs:** This is the one published training small enough to compare with ours, though no time is given. Their weights are not public. Beat these rows with a projected pair state plus our factor, or with the public networks of [rende-2025-foundation-weights](rende-2025-foundation-weights.md) after averaging.

**Read:** J1-J2 section, appendix D and its table; the data analysis was skimmed.
