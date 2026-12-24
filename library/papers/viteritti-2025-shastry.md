---
title: Transformer Wave Function for two dimensional frustrated magnets: emergence of a Spin-Liquid Phase in the Shastry-Sutherland Model
authors: L. L. Viteritti, R. Rende, A. Parola, S. Goldt, F. Becca
year: 2025
link: https://doi.org/10.1103/physrevb.111.134411 (read as https://arxiv.org/abs/2311.16889)
code: none given
code_licence: 
models: ShastrySutherland
systems: periodic L = 6 to 18 at J = 0.8, and scans in J
energy_kind: variational, extrapolated, exact
comparable: yes: S.S per site in units of the dimer coupling, periodic
read: part
experiments:
entries: 
added: 2026-12-24, Claude
---

**Main result:** A transformer with 2, 4 and 8 layers gives the listed energies at J = 0.8 for most sizes. The authors find a narrow spin liquid between the plaquette and the Neel phase.

**What we use it for:** The table gives three network depths and a variance extrapolation for each size, so it tells how much room is left: 1.3e-4 on 10x10, 2.3e-4 on 12x12 and 2.7e-4 on 14x14 (our subtraction).

**Watch out for:**
- For L = 16 and 18 only one energy is given and there is no extrapolation. These runs use local attention, a cheaper network, so they may be weaker (our inference).
- J = 0.7 has no energies in this table.
- Errors are only said to be "on the last digit".

**Energies against the listed ones:**

| Cell | Theirs | Listed | Difference |
|---|---:|---:|---:|
| 12x12, J = 0.8 | -0.449078 | -0.449078 | this is the listed value |
| 14x14, J = 0.8 | -0.448929 | -0.448929 | this is the listed value |
| 16x16, J = 0.8 | -0.448881 | -0.448881 | this is the listed value |
| 18x18, J = 0.8 | -0.448859 | -0.448859 | this is the listed value |
| 10x10, J = 0.8 | -0.449329 | -0.449342(4) | +1.3e-5, above |

**On our CPUs:** Around 300,000 parameters trained on GPUs, no weights published. Use it only for the room that is left.

**Read:** abstract, network description, energy table and its text.
