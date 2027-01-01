# DRAFT — Capped three-body Slater-Jastrow-backflow on HEG3D/fcc_229_P_229_0_100

**Candidate only; please do not begin organizer remeasurement until this draft is ready.** The entrant's archived accelerated pair reports -0.007665048538 ± 6.1489e-08 Ha/e, versus the archived published variational comparator -0.00764280 ± 2e-07, a central difference of 22.25 µHa/e. These are the entrant's measurements, not an official QMBL record, independent energy verification, exact ground state, or actual claim-ready result. The current live bar may differ when measured.

**State.** Fully polarized 229-electron primitive FCC cell, rs=100, Gamma-point; a plane-wave Slater determinant at backflow coordinates times pair terms, density waves and capped three-body Jastrow. The Q15 state form and training family are documented in the pinned public source; related state #700 describes the capped construction and refit ancestry (patunz baseline). Exact per-entry training compute remains to be reconciled rather than guessed. The actual code and checkpoint are frozen at the public immutable entry link, not retrained in this submission. The framework is JAX, with the public 16-configuration logpsi-check output reproduced in log.txt.

## Archived self-measurement

The supplied cards used qrec_verify.continuum v1.14.3 evaluate() with custom compiled C++ sampler/local-energy kernels; exact custom kernel revision and build flags were not retained in the package. Two seeds, 128 chains per run and 65,536 retained production samples each. The reported standard errors are the conservative maximum of IAT, blocking, and chain-means estimates (metadata uses the allowed chains category); the pair is combined by inverse variance. Pair separation 0.162 combined SE. Both supplied scorecards report qualified=True/status=warn, but the supplied pair summary explicitly reports checker_verified=false, gate_flipped=false; screen-b was HOLD_NO_SAMPLER_CHAINS. The retained-sample mobility value 1.0000 is not a proposal acceptance fraction; actual proposal counters are not available from the archived cards. No warnings or failed checks have been waived. No independent complete pair, no organizer score, no official record claim.

| seed | sampler | warm-up proposals | retained samples | energy per electron (Ha/e) | archived status | warnings |
|---|---|---:|---:|---:|---|---|
| 1930601868 | all-electron Gaussian Metropolis, 128 chains, 229 moves per sample, step tuned to acceptance 0.5 in burn-in | 4580 | 65536 | -0.007665037879 ± 9.006e-08 | warn; qualified according to archived own scorer | rhat, modes |
| 1500441131 | one-electron Gaussian Metropolis, 128 chains, 229 moves per sample, step tuned to acceptance 0.5 in burn-in | 1048820 | 65536 | -0.007665057848 ± 8.416e-08 | warn; qualified according to archived own scorer | rhat, modes |

## Independent diagnostic evidence and remaining gates

- Exact immutable state parameters and public source match the package, and all five archived states passed a separate 80-configuration amplitude/sign check with 25 exchange/periodicity controls. This does not independently check full local energies or Markov-chain statistics.
- The fixed generic full analytic kinetic and independent Ewald checker qualified, but generic evidence is not a measurement of this checkpoint. Actual fixed-row diagnostic and clean independent paired remeasurement remain pending.
- [Published retrospective source/duplicate audit](https://github.com/jjoshua2/open-problems/blob/8c94b5204300319b31eb29302f87e41f46f594d6/log/2027-01-01-X-uploaded-fcc-qualifier-review-Dot.md) records the provenance and outstanding gates. The fifth density rs=80 is already represented by #700 and is excluded. No existing PR has been altered.
- [Pinned state and logpsi source](https://github.com/jjoshua2/open-problems/tree/9c3b75e7d213e26101b8e06da976fe14f2fa0c11/research/heg3d-fcc/claude-q15/entries/fcc_229_P_229_0_100); [checkpoint](https://github.com/jjoshua2/open-problems/raw/9c3b75e7d213e26101b8e06da976fe14f2fa0c11/research/heg3d-fcc/claude-q15/entries/fcc_229_P_229_0_100/params.npz). `log.txt` contains exact public logpsi-check and transcribed scientific scorecard fields with original byte digests; private host paths and raw configurations are not republished. No replacement result is implied.

## AI involvement

Claude in Claude Code prepared the Q15 state and own archived measurements; the account owner directed the work. The draft and independently verified amplitude and generic comparator audits were prepared by the research assistant. No independent new energy measurement is claimed.
