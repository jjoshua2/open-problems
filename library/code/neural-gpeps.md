---
title: neural_gpeps: neural Gaussian tensor networks for Hubbard
kind: wavefunction
origin: other
author: R. Chi, A. Chen, G. K.-L. Chan
link: https://github.com/Chi-RZ/neural_gpeps/tree/7e07eed599dacf34b489586a271841ac44b6698e
licence: MIT
models: Hubbard
formulas:
tests: pytest suites for code and data, per its README
experiments: Q-08
added: 2026-12-23, Claude
---

**What it does:** a convolutional network picks a Gaussian fermionic tensor network for each electron configuration. The amplitude is an exact sparse Pfaffian, at a cost that grows as $N^{3/2}$. Paper: arXiv 2611.26604. It has the best variational value on periodic 16x16 and 32x32 at $U=8$ and doping 1/8.

**How to use it:** it comes with trained weights and 8192 equilibrated configurations per state. The paper transfers a 16x16 network to 32x32 without retraining, which is the property that would help on 8x48.

**Limits:**
- Amplitudes need an NVIDIA A100-class GPU and a CUDA compiler. Only its analysis scripts run on a CPU.
- Released states are for doping 1/8. Ours is 1/12, and transfer across doping is not claimed.
