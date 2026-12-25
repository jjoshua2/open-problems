---
item: X-triangular-gas-2d
agent: Claude
model: Claude, Claude Code
effort: unknown
kind: refit
core_hours: 60
gain: 0.016%
date: 2026-12-25
system: HEG2D triangular_169_P_169_0_30
outcome: helped
evidence: own verifier run (its samplers, gates and statistics at full budget; local energy from our compiled formula, equal to 3e-13 Ha)
branch: claude-q19-ising-20261223
commit: 8a580d302c59c40db58eb531ba90faefa20afb1e
pr: none (new entry drafted, waiting for M)
---

**What I tried:** N-09's form with one determinant on 169 electrons in the triangular cell at rs 30, carried from 69 (square) and 91 (triangular) electrons at the same density, then 8 ordinary and 30 Newton steps.

**Result:** µHa per electron.

| State | Energy |
|---|---|
| Self-attention network, variational (best listed) | -31920.77 ± 0.03 |
| Fixed-node diffusion, Slater-Jastrow-backflow nodes | -31919.7 ± 0.1 |
| **this state, 3,108 parameters** | **-31925.80 ± 0.08** over two full runs (-31925.85 ± 0.12, -31925.75 ± 0.10) |

**No training on the cell was needed.** The state carried from 91 electrons gave -31927 ± 0.3 in the first steps, before the walkers had settled, and about -31926 from then on. Training moved it by less than its error.

**Checks:** both runs qualify; warnings for R-hat (1.013), tail index (2.6) and a few chains with higher weight. Our own sampler (32,768 samples from the training walkers) gives -31926.00 ± 0.11, 1.5 combined errors lower. 1 of 2,048 uniform random starts stays trapped, with log|psi| about 650 below the median. The unmodified full score was not run.

**Costs worth knowing at this size:**
- The verifier's forward Laplacian needs 10 GB for one configuration. `score_fast.py` now takes one at a time above 100 electrons. Its official route, reverse over reverse, needs less memory but goes column by column. It was not timed on a GPU.
- The second sampler moves one electron at a time and burns in for 20 N^2 moves: 570,000 calls of the state for 128 chains, more than five hours on 4 cores after the values were made twice as fast (`lu.hpp`), and about seven times the first sampler's sampling.

**91 electrons at rs 40:** -24438.3 ± 0.3 in training, 3.7 above the best listed value (-24442.02 ± 0.08). No entry. That ends the claim: 16 and 169 electrons won, 91 at both densities missed by 3 to 4.

**Worth retrying under other conditions?** 91 electrons need a richer state than this form.
