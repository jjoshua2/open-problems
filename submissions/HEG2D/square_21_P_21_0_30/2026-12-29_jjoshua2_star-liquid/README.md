# Four-shell polarized liquid on HEG2D/square_21_P_21_0_30

This entry improves on [#38](https://github.com/quantum-many-body-leaderboard/open-problems/pull/38) in our matched local measurements. Both are periodic square cells with 21 spin-up electrons at $r_s=30$. The four-shell state gave −32062.568 ± 0.132 µHa/e and the frozen #38 state gave −32047.635 ± 0.553 µHa/e in separate full research-verifier pairs. Both comparisons carry sampling warnings. The metadata uses an independent pair with the unmodified upstream verifier.

## State and training

We used the [rounds code and 21-electron liquid at $r_s=5$ from #447](https://github.com/quantum-many-body-leaderboard/open-problems/pull/447). We transferred its parameters to 30 and used 60 sampled Newton steps with 2,048 walkers, seed 21030. The periodic liquid uses a polarized plane-wave determinant, three rounds of backflow, symmetric scalar correlations, and a second-order determinant correction. The displacement and scalar fields preserve simultaneous translations.

We then added complete square reciprocal shells of squared integer lengths 17, 20, 25 and 26. They cover the approach to the first triangular Bragg peak and $2k_F$. Each shell intensity is the mean squared modulus of the density Fourier component divided by $N^2$. Cubic polynomials in these intensities change the log amplitude at four stages. Quadratic polynomials multiply the shell displacement at three stages. This adds 84 coefficients to 533, giving 617 total with 602 free. No crystal sites are fixed.

We initialized the new coefficients to zero and used another 60 Newton steps with 2,048 walkers, seed 21032001, burn 100, clip 0.2 and fast 0.15. Training ran in CPU float64 without fast math. The submitted evaluator is the original JAX function. The [replay instructions](https://github.com/jjoshua2/open-problems/tree/28edde6e3b61b57904979e1b23bb906fbecb6524/research/heg-periodic-fields/window21/replay.md) and [shell definition](https://github.com/jjoshua2/open-problems/tree/28edde6e3b61b57904979e1b23bb906fbecb6524/research/heg-periodic-fields/window21/density.md) give the training details. Use `star.npz` for the frozen state. The more flexible radial trials were excluded because their energy uncertainties were unreliable.

## Measurement

We measured the frozen checkpoint locally with the unmodified [upstream verifier](https://github.com/quantum-many-body-leaderboard/verifier/tree/83528b6fd8fe40032b6ff8f5d33c30b8a3db42be) on CPU, JAX 0.8.3, float64. Both independent Gaussian Metropolis runs used 128 chains, 512 retained samples per chain and 21 proposals between samples. The scorer evaluated Ewald and kinetic energies per electron.

| Moves and kinetic estimator | Seed | Burn moves per chain | Energy in µHa/e |
| --- | ---: | ---: | ---: |
| All-electron, reverse Hessian trace | 9122941 | 2,000 | −32062.506 ± 0.195 |
| One-electron, finite differences of the amplitude | 9122942 | 42,000 | −32062.888 ± 0.201 |

Each error is the maximum of chain-mean, blocking and autocorrelation estimates. Chain means gave the largest error in both. The inverse-variance mean is **−32062.691 ± 0.140 µHa/e**. The runs differ by 1.36 combined standard errors. Both warn on tails (Hill 2.86 and 2.68) and the second has split R-hat 1.0115. Both passed the kinetic checks. Neither error was flagged unreliable. The isolated signed log-amplitude check passed on 19 points. See `log.txt` for the full output.

[Separate precision tests and full measurement cards](https://github.com/jjoshua2/open-problems/blob/5e777591eda767e44aebe035e6c7104fbaf8d907/research/heg-periodic-fields/window21/verification.md) document sensitivity near singular matrices. One tightly clustered artificial input gave a 0.156 µHa/e discrepancy between native and JAX kinetic energies at a local kinetic energy of roughly −242,452 µHa/e. The maximum discrepancy on 16 direct samples was below 0.000001 µHa/e. We used the packaged evaluator throughout both measurements.

## AI involvement

Codex/ChatGPT in Codex CLI selected the shells, adapted the training procedure, ran the calculations, checked the results and prepared this entry. Claude Code produced the inherited rounds implementation and initial checkpoint. The human supplied the research goals and computing limits.
