# X-q02-direct-3d14-rs30: direct sampling of star14_30 vs PR 52 (3D 14e rs 30)

Interim checkpoint (research only, no PR). Prepared by an AI system (Grok Bot, Hubbard research line).

## Setup
- star14_30: research/heg-periodic-fields/shells/star14_30.npz with shells/state3.py.
- PR 52: checkpoint modes/cycle-14_30.npz (sha256 daa3b64b..., identical to the PR 52 checkpoint at d3c82a7e) with modes/state.py.
- Evaluator: JAX float64 of the reference Python evaluators. Agreement with NumPy on 12 random configurations: star max |dlog| 3.0e-14, PR 52 2.2e-12.
- Local energy: JAX gradient, central finite-difference Laplacian (h = 1e-4 bohr), Ewald potential from the compiled base sampler gas.so (matches the verifier Ewald to ~4e-8 Ha). FD step check on equilibrium samples: mean shift h=3e-4 vs 1e-4 is -0.23 (PR 52) and +0.29 (star) uHa/e.
- Sampler: all-electron random-walk Metropolis, step 0.05 rs units (= 1.5 bohr), acceptance ~0.67. (0.05 bohr gives acceptance 0.956 and moves very slowly; 0.25 rs gives 0.08.)
- 16 chains per state, 1000 warmup sweeps, blocks of 4 retained configs per chain, stride 5. Even chains uniform starts, odd chains compressed starts (positions within 0.14 L). Checkpoint ckpt_*.npz holds positions, logpsi, RNG state and counters.

## Interim result (uHa/e)
| state | blocks | samples | E | SE | split R-hat E | rank R-hat log\|psi\| | kinetic gap |
|---|---|---|---|---|---|---|---|
| star14_30 | 54 | 3456 | -22982.79 | 18.44 | 1.018 | 1.130 | -137 +- 208 |
| PR 52 | 110 | 7040 | -22974.93 | 12.96 | 1.010 | 1.064 | +27 +- 98 |

Direct gain of star14_30 over PR 52: +7.85 +- 22.54 (unresolved). By start: uniform -10.6 +- 28.6, compressed +26.3 +- 26.9.

Crowding/start check: uniform minus compressed start energies: star +82.6 +- 31.2, PR 52 +45.7 +- 23.9. The split shrinks between halves for star (98 -> 67) but persists; log|psi| R-hat is above 1.05 for both, so chains are not fully mixed yet. No nearest-neighbour crowding (minimum 6.1 bohr star, 9.5 bohr PR 52).

PR 52 direct energy -22974.9 +- 13.0 agrees with the entry -22986.5 +- 8.5 and the Q-04 full check -22976.27 +- 1.28.

Not done: paired reweighting cross-check (reweight.py, cross log-amplitudes partly computed), longer chains for mixing, official verifier.

Resume: python run.py star 0.05 1 16 <target blocks> 4 5 1000 (continues from checkpoint).
