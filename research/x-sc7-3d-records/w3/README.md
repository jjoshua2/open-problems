# Checkpoint 3 (2026-12-24, Hubbard): repulsive cusp start, rs 10 CI x Jastrow

Energies in microhartree per electron. Listed rs 10: -53,143.6(2.5).

## Sanity checks
- pol7.py always adds the cusp term (rs/4) R exp(-R^2), even with all parameters zero, so its default state is not a bare Slater.
- Bare Slater (cusp switched off): pointwise local energy vs the verifier's own Slater (qrec_verify.continuum, op-verify 1 / qrec_verify v1.14.3) on 256 random configurations: kinetic agrees to 2.2e-6 uHa/e, the fitted Ewald potential differs by up to 0.23 uHa/e (mean about 0.01). A denser potential fit did not reduce this. VMC of the bare Slater: -46,882 +- 118 (verifier HF -47,014.25).
- Repulsive tapered cusp u = -(rs/(4B)) exp(-B R) (1 - (2R/L)^2)^3: B=1 gives -51,039 +- 78, B=2 gives -49,436 +- 82 at round 0, both below HF.

## rs 10 results (independent VMC, split R-hat)
| state | energy (uHa/e) | split R-hat |
|---|---:|---:|
| bare Slater | -46,882 +- 118 | 1.001 |
| Slater + repulsive cusp B=1 | -51,039 +- 78 | 1.004 |
| Jastrow (cusp + Gaussians + shells) + like-spin backflow, 44 rounds | -52,205 +- 36 | 1.006 |
| same Jastrow x CI K=13 (fixed CI coefficients) | -52,438 +- 59 | 1.006 |
| x CI K=37 | -52,795 +- 46 | 1.007 |
| x CI K=61 | -52,986 +- 39 | 1.006 |
| x CI K=112 | -53,034 +- 44 | 1.000 (logpsi 1.012) |
| x CI K=202 | -52,918 +- 48 | 1.019 |

K counts individual determinants, cut at symmetry-shell boundaries of the cut-6 CI (st6_rs10.npz).
No state is below the listed value. No crowding check or verifier score was run.
Three-electron terms: freeing them made the SR step blow up (parameters ~1e12, energy ~1e6), so they stayed frozen.
CI training with CHUNK (the full batch asked for 21.9 GB) did not improve on the fixed-coefficient states.
Scripts: pol7b.py (state), train2.py (capped SR, CAP 0.02, DAMP 0.01, CHUNK), vmc3.py (independent VMC).
