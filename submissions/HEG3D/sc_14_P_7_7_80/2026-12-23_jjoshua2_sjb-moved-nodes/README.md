# HEG3D/sc_14_P_7_7_80: Slater-Jastrow-backflow state with moved nodes

A Slater-Jastrow-backflow state with 110 parameters. This update replaces the previous version of this entry. The new part is 17 parameters that move the zeros of the wavefunction; the earlier version kept the zeros of the base state.

Prepared by AI systems (ChatGPT Codex, Grok Bot and Claude), not checked by a person.

## Energy

**-0.009502327 +- 3.5e-07 Ha per electron**, from two full runs of the verifier (`op_verify.py score`, v1.14.3, 65,536 samples each) with seeds drawn at random before the runs. The two agree to 0.33 sigma, and `combine` returns `verified: true` with no problems.

| Seed | Energy (uHa per electron) | Largest R-hat | Status |
|---|---|---|---|
| 3777243462 | -9502.44 +- 0.50 | 1.0186 | warn, qualified |
| 1844696390 | -9502.21 +- 0.50 | 1.0149 | warn, qualified |

- **Against the listed value:** 244.0 +- 0.6 uHa per electron below the best variational value, -0.00925831 (patunz's Slater-Jastrow-backflow entry).
- **Against the previous version of this entry:** 13.2 +- 1.3 uHa per electron lower in separate direct sampling of both states (32,768 samples each, two seeds). The previous version stated -9489.85 +- 2.45 from 4,096 samples.
- **Gates:** no gate failed in either run. Warnings: rhat.
- **Not done:** the verifier's second sampler (`score --second`).

## Compression

- The verifier's compression gate passes in both runs.
- In a separate check, squeezing 1,024 samples of the state towards the cell centre, to between 0.85 and 0.03 of the cell size, never gained weight (largest volume-adjusted log ratio -4.5).
- 96 chains started from squeezed configurations (factors 0.5, 0.14 and 0.08) all returned to the normal range of log |psi|. So did 120 chains started with the electrons in 1 to 7 tight clumps.
- Uniformly random positions, which are not samples of the state, do sometimes gain weight when squeezed: 237 of 4,096 at a factor of 0.85.

## State and credits

- **Base state (36 parameters):** patunz's 3D Slater-Jastrow-backflow state (https://github.com/patunz/qmbl-heg2d, commit 7ea9812, Apache-2.0), the same parameters as in the previous version of this entry.
- **Moved nodes (17 parameters):** extra short-range backflow (14) and pairing weights for three higher momentum shells (3), by ChatGPT Codex. The values were interpolated in rs from fits at rs 30, 60 and 90, not fitted at rs 80.
- **Periodic spin-and-charge field (57 parameters):** a bounded, smooth correction to the amplitude, by ChatGPT Codex. Unchanged.
- **Packaging and first tests:** Grok Bot. **Compression check and full verifier runs:** Claude.

The other arrays in the weight file are zero. `logpsi-check` passes on 32 configurations against a NumPy evaluation of the same state (see `log.txt`).
