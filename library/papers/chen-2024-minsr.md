---
title: Empowering deep neural quantum states through efficient optimization (MinSR)
authors: A. Chen, M. Heyl
year: 2024
link: https://doi.org/10.1038/s41567-024-02566-1
code: https://doi.org/10.5281/zenodo.7657551 (archive 11082907: code, figure data and three trained 10x10 networks), also https://github.com/ChenAo-Phys/MinSR
code_licence: MIT in the code archive; CC-BY-4.0 on Zenodo
models: J1J2, Heisenberg
systems: periodic square J1-J2 at J2 = 0.5 (10x10, 16x16, 20x20 gaps) and triangular at J2 = 0.125
energy_kind: variational, extrapolated
comparable: yes for the energies per site; the gaps are extrapolated
read: part
experiments:
entries: 
added: 2026-12-24, Claude
---

**Main result:** The same sample-space solve as in [rende-2024-vit-weights](rende-2024-vit-weights.md), found independently, trains residual networks of up to 64 layers. The best 10x10 energy is -0.4976921(4) with 1,071,488 parameters. Their zero-variance extrapolation for this cell is -0.497715(9).

**What we use it for:**
- The data file of figure 2c gives the only clean number we found for one Lanczos step on a strong network at large size. On 16x16 the network with 139,008 parameters goes from -0.4967935 to -0.496883. Against their extrapolated -0.4969375(5) that is 62% of what was missing (our arithmetic).
- Three trained 10x10 networks. By file size and the naming they match 34,944, 139,008 and 1,071,488 parameters, with energies -0.4976274, -0.4976619 and -0.4976921. That match is our inference.

**Watch out for:**
- The article's text quotes -0.4967163(8) for 16x16, the data file has lower values. Both are above the listed -0.496914.
- The extrapolated values are no bounds. They do tell us how much room is left: on 10x10 at J2 = 0.5 only 2e-5 below the listed value.

**Energies against the listed ones:**

| Cell | Theirs | Listed | Difference |
|---|---:|---:|---:|
| J1J2/square_100_P_0.5 | -0.4976921(4) | -0.4976939(2) | +1.8e-6, above |
| J1J2/square_256_P_0.5 | -0.496883 (data file, one Lanczos step) | -0.496914(5e-7) | +3.1e-5, above |

**On our CPUs:** Training used A100 cards. The two smaller networks are the smallest strong published J1-J2 states we found and can be evaluated on a CPU. With the 62% share a Lanczos step or our factor would bring them to about -0.49768 and -0.49769 (our estimate), just short of the listed value. The largest one might pass at about -0.49771, but its amplitude is too costly for the nested local energy on 4 cores.

**Read:** main text, methods on Lanczos step and extrapolation, data files, list of the archive; networks not run.
