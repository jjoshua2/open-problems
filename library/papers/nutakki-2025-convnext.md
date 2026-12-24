---
title: Design principles of deep translationally-symmetric neural quantum states for frustrated magnets
authors: R. P. Nutakki, A. Shokry, F. Vicentini
year: 2025
link: https://doi.org/10.1103/ybgv-35jm (read as https://arxiv.org/abs/2505.03466)
code: https://github.com/NeuralQXLab/convnextnnqs (branch with_data holds trained parameters as opt.mpack, with logs and measured energies)
code_licence: none shown on the repository page: ask the authors before an entry
models: ShastrySutherland, J1J2
systems: periodic 6x6, 8x8, 10x10 Shastry-Sutherland at J = 0.8; periodic 10x10 J1-J2 at J2 = 0.5
energy_kind: variational
comparable: yes: the 10x10 Shastry-Sutherland value is the listed one
read: part
experiments:
entries: 
added: 2026-12-24, Claude
---

**Main result:** A small modern convolutional network (6 blocks, 72 features, kernel 3, about 260,000 parameters) matches transformers on two frustrated magnets. It reads the lattice in 2x2 patches, which cuts the cost by four and also lowers the energy. On 10x10 Shastry-Sutherland it gives -0.449342(4), the listed value.

**What we use it for:** **The trained state behind a listed value is public.** The repository holds three independent runs for this cell. The best one reads -179.73684(156) in their units, which is -0.4493421(39) per site, with a variance that means 0.0021 per site for one sample (our conversion). Its energy file is folder `data/files/L10/benchmarks/shastry/2`.

**Watch out for:**
- No licence is shown. Reading and testing is one thing, an entry built on the parameters needs the authors' consent and credit.
- For L above 10 the authors found training unstable and suggest starting from a smaller size.
- The lowest single step in their logs is lower than the careful measurement. Quote the measurement.

**Energies against the listed ones:**

| Cell | Theirs | Listed | Difference |
|---|---:|---:|---:|
| ShastrySutherland/square_100_P_J0.8_Jd1 | -0.449342(4) | -0.449342(4) | this is the listed value |
| J1J2/square_100_P_0.5 | -0.497583(6) | -0.4976939(2) | +1.1e-4, above |

**On our CPUs:** Training took 10,000 steps with 4,096 samples on 8 A100 cards. Evaluating is within reach: at most about 1e7 operations per plain amplitude (read off their figure 7), times 16 for point group and spin flip. A Lanczos step or our factor should reach about -0.44942 (our estimate: 62% of the distance to the extrapolated -0.44947 of [viteritti-2025-shastry](viteritti-2025-shastry.md)), 8e-5 below the listed value. At roughly 20 to 40 s per sample and 2,000 to 7,000 samples that is half a day to three days on 4 cores.

**Read:** sections on network choices, benchmark table, optimisation protocol; configuration and measurement files in the repository; parameters not run.
