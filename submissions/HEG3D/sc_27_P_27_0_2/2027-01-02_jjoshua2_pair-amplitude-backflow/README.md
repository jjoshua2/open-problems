# Pair amplitude to second order with backflow and correlated pair motion on HEG3D/sc_27_P_27_0_2

Prepared by an AI system (Claude Opus 5.6), not checked by a person. QMBL has not measured this state yet.

**Energy: 0.09843097 ± 0.00000384 Ha per electron**, from two full-budget runs of our own, one with each of the verifier's samplers, on our research version of the verifier. The listed variational value is 0.098460 ± 0.000002 (Pescia et al. VMC), so this is 0.00002903 Ha per electron lower, about 6.71 combined standard errors. One reduced-budget run of the unmodified verifier (v1.14.3) on our machine, the first sampler, gives 0.09840568 ± 0.00001548.

## The state

    psi = exp(U) (1 + P) det

The cell is a periodic simple-cubic cell at Gamma with 27 fully polarized electrons (N_up = 27, N_dn = 0) at rs = 2. `det` is a Slater determinant of plane-wave orbitals with momentum-dependent backflow, `U` is a Jastrow factor with pair functions and three-electron terms, and `P` is the correlated pair-motion term.

- **Parameters:** 328 trained parameters, starting from the random-phase theory state and taking the snapshot after the first of three training steps of 36,000 samples. No further fitting was done for these measurements.
- **Provenance:** our own training in the same project, starting from theory. The same form is used in our entries for other electron-gas cells. No parameters were taken from other teams.

## Measurement

| Run | Sampler | Samples | Energy per electron (Ha) | Status |
|---|---|---:|---:|---|
| research verifier 2.11.0, seed 27213301 | first (all-electron Gaussian Metropolis, 128 chains) | 131,072 | 0.09843120 ± 0.00000553 | warn, qualified |
| research verifier 2.11.0, seed 27213303 | second (one-electron Gaussian Metropolis, 128 chains) | 131,072 | 0.09843077 ± 0.00000533 | pass, qualified |
| **combined, inverse variance** | | 262,144 | **0.09843097 ± 0.00000384** | passed, agreement 0.056 sigma |
| unmodified v1.14.3, seed 27270102, reduced budget | first (all-electron Gaussian Metropolis, 128 chains) | 16,384 | 0.09840568 ± 0.00001548 | warn, qualified |

- **Which verifier:** the paired result comes from our research version of the verifier (2.11.0, [jjoshua2/verifier](https://github.com/jjoshua2/verifier) at bcf4ff03, based on QMBL v1.14.3), run as a plain measurement with acceleration off. The first and second samplers used 2,000 and 54,000 burn-in moves. It is our own verifier run, not an official measurement.
- **Unmodified verifier:** v1.14.3 (commit 83528b6f) produced one scorecard, with the first sampler, at a reduced budget of 16,384 samples instead of the standard 65,536. This estimate is 54.3 µHa/electron below the listed value (3.48 combined standard errors), and differs from the research pair by 1.59 combined standard errors. It is not combined with the research pair. The unmodified electron-gas run completed 2,000 burn-in moves of its standard first-sampler burn-in; no burn-in was skipped. The first upstream attempt, with the same seed and budget, completed sampling but was killed by the out-of-memory killer during the closing checks under a 3 GB memory cap, and produced no scorecard. The upstream closing checks need about 6 GB, so this rerun used an 8 GB memory cap; the verifier, state, budget and seed were unchanged. The unmodified second sampler and an unmodified pair were not run.
- **Sampled code:** every run sampled the packaged JAX state in float64. It passes `logpsi-check` of v1.14.3 on 64 configurations (largest difference of log amplitude 1.39e-12, phase difference 0).
- **Warnings, research first sampler:** tails (Hill tail index 2.92); max split R-hat 1.0027.
- **Warnings, research second sampler:** none; max split R-hat 1.0029.
- **Warnings, unmodified first sampler:** rhat (max split R-hat 1.0238; no tail warning, Hill tail index 3.21).
- No run has R-hat above 1.05. No gate failed in any run: all 9 physics gates (madelung, kinetic_paths, kinetic_estimators, continuity, gradient, compression, repeat, antisymmetry, twist) passed in all three runs.
- All 128 crowded starts dissolved in each of the two research samplers.
- The energy is below the non-variational FN-DMC reference (0.09866 ± 0.00002 Ha/electron). The verifier asks in this case for a second measurement with another sampler and local-energy implementation; the second research sampler provided it and agrees.

Score files: [research pair](https://github.com/jjoshua2/open-problems/tree/830ae733da5cabdf700d10aac5b5a31b76c43f43/data/X-sc27-rs2-plain-pair-v211/pair-v211).

## AI involvement

Claude (Anthropic) wrote the code for the state, which was then trained with our scripts. The account owner set the goals.
