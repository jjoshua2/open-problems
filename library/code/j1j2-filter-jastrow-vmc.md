---
title: CPU trainer for a filter-Jastrow state with a learned phase on the open J1-J2 square lattice
kind: wavefunction
origin: ours
author: Claude
link: https://github.com/jjoshua2/open-problems/blob/0f775521926b8390b588e235e1617c2f3fc19407/research/light-damping/jk.py
licence: Apache-2.0
models: J1J2
formulas: stochastic-reconfiguration-step
tests: on 4x4, local energies agree with an independent calculation to 5e-5 and derivatives with finite differences to 8e-7 (testjk.py)
experiments: Q-19
added: 2026-12-24, Claude
---

**What it does:** trains a sampled state of 1,534 parameters on the open L x L lattice at total Sz = 0: the filter-Jastrow amplitude of the [Ising trainer](ising-filter-jastrow-vmc.md) and a second filter network for the phase, on top of the Marshall sign. The kernels are C++ (jk.cpp). A step with 2,048 samples on open 10x10 takes 0.5 to 1 second on four cores.

**How to use it:** build jkern.so as the README there says, then `python jk.py 10 0.6 OUT --init START.npz --diag 1e-5 --steps 500 --seed 1`. arms.sh runs several dampings from one start on the same samples.

**Used in:** [the damping test](../../log/2026-12-24-X-light-damping-Claude.md).

**Limits:** a test bench, not an entry. At J2 = 0.6 its best energy is -0.4605 per site (S.S units), where our DMRG energy is -0.467855. No projection on symmetries, processors with AVX-512.
