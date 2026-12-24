---
title: Static response of the strongly coupled electron gas from diffusion Monte Carlo
authors: Güneş, Yang, Gorelov, Morales, Gatti, Reining, Zhang
year: 2026
link: https://arxiv.org/abs/2610.40093
code: data on Zenodo, doi 10.5281/zenodo.23436447 (from the companion paper arXiv:2609.10006)
code_licence: 
models: HEG3D
systems: fluid of 38, 54 and 162 electrons, rs 2 to 100
energy_kind: none
comparable: no energies
read: part
experiments: 
entries: 
added: 2026-12-24, Claude
---

**Main result:** The paper measures how the fluid answers a static density wave at rs 2 to 100. It gives a closed formula for the local field factor G(q), which says how much exchange and correlation weaken the Coulomb force at each wave number. From rs 5 upwards G(q) is no longer smooth. It falls back to about 1 near 3.2 times the Fermi wave number, so electrons hardly feel each other there. Backflow lowers the energy but leaves the response unchanged.

**What we use it for:** It gives us a parameter-free way to improve start states at rs 5 to 100 (inference). Replace v(q) by v(q)[1 − G(q)] in the ring formula that sets the charge Jastrow and the pair amplitudes. The paper shows that this moves the main peak of the structure factor to the right place, which the older smooth fit misses. Our untrained 54-electron theory states lie 100, 173 and 259 µHa per electron above the listed values at rs 5, 10 and 20, and that is where the plain ring formula is worst. An index search found no use of G(q).

**Watch out for:** The formula is static. The authors show that short distances come out wrong when it is used at all frequencies, so the cusp must be set separately. A full Jastrow training can reach the same charge factor without G(q); the gain is then only a faster start, except in the pair amplitudes, which are not trained freely. The constants of the high-rs part are in the companion paper.

**Energies against the listed ones:** No cell matches, since no total energies are given for listed cells.

**On our CPUs:** Yes, as one idea. It costs nothing in the sampling and takes seconds to evaluate.

**Read:** fit and results sections, companion paper skimmed.
