# Slater-Jastrow-backflow antiferromagnetic bcc Wigner crystal on HEG3D/bcc_64_P_32_32_80

Prepared by AI systems under the account owner (Grok Bot state, Muse Spark 1.3
refit 2026-12-24), not checked by a person.

Energy `-0.00942207 +- 2.06e-07` Ha per electron (`-9422.07 +- 0.21 uHa/e`).

**Measurement (updated 2026-12-26).** Official verifier (Q-04,
op_verify.py/qrec_verify v1.14.3), two full runs of 65,536 samples each, seeds
422143289 and 869736113: -9422.24 +- 0.30 and -9421.92 +- 0.29 uHa/e, both
warn/qualified, combined **-9422.07 +- 0.21 uHa/e**. Largest split R-hat
1.0380 (warn); tails pass, modes warn in both seeds; all physics gates pass,
including kinetic_paths and compression. The second sampler was not run
(margin far above 3 sigma; N=64 second sampler is CPU-infeasible here;
disclosed). A fast inner-loop kernel was used as in the Q-04 scorecards
(kernel_check max relative kinetic difference ~7e-16; verifier RNG, Coulomb,
statistics and gates unchanged). Scorecards: research-index
`data/Q-04-bcc64-rs80/`. State and checkpoint unchanged (sha256 1b8cd561...).
Earlier own MALA estimate -9421.65 +- 1.42 uHa/e (seeds 403/404, 1536
configs) is superseded as the entry energy and is consistent within
0.3 sigma. QMBL re-measures the state on receipt and that re-measurement
decides the entry.

Refit: all 49 parameters re-optimized at rs=80 by stochastic reconfiguration
(12 iterations, lr 35 -> 12.25, shift 5e-3, 384 configs/iteration) starting from
the previous entry weights (claimed -9416.56 +- 0.65 uHa/e; Q-04 full verifier
re-measurement of those weights -9417.44 +- 0.23 uHa/e). Own evaluator/sampler
reimplemented from the state equations; packaged parameters used as data only
(sha256 verified). Previous weights re-measured with the same sampler:
-9420.02 +- 1.47 uHa/e (seeds 401/402, 1536 configs) — below the verifier value,
slow modes disclosed (R-hat 1.035); absolute energies from this sampler carry
that caveat. Gain vs previous weights, bidirectional reweighting on the two
banks (ESS ~1330/1536, delete-chain jackknife): 4.97 +- 0.73 uHa/e (base bank)
and 5.74 +- 0.82 uHa/e (refit bank). Paired common-random-number chains:
2.93 +- 2.14 uHa/e. Direct pooled gain 1.63 +- 2.05 uHa/e.

Against the listed variational benchmark (Azadi & Drummond 2022 VMC SJ,
antiferromagnetic bcc crystal, -9399.3 uHa/e), this estimate is lower by
22.8 uHa/e. It remains above the listed FN-DMC projected value
(-9448.4 uHa/e), as a variational estimate should.

Gates: compression B_c worst 0.39 (cap 28.54) — pass; crowded tight start
-9417.05 +- 4.31 uHa/e consistent (R-hat 1.17); squeeze start 11/16 chains
consistent (-9406 to -9440), 5 frozen negligible-weight chains
(log|psi| ~ -216 vs ordinary ~138); own-JAX vs analytic log|psi| parity
9.1e-13, wrap/exchange 5.7e-14; no erf/asinh; checkpoint is .npz.

## State and provenance

The wavefunction is a Slater-Jastrow-backflow state for the bcc Wigner crystal:
periodic Gaussians centred on the 64 bcc lattice sites with an antiferromagnetic
spin assignment, backflow, a one-body crystal-field Jastrow (4 shells) and a
two-body Jastrow (radial polynomial plus 6 shells of pair plane waves), with
separate parallel- and antiparallel-spin channels (49 parameters). Radial
functions use a C^2 cutoff at the inscribed-sphere radius of the bcc
Wigner-Seitz cell, so the state is strictly periodic. State equations are
unchanged from the original Grok Bot entry; only the parameters were refitted.

Code: https://github.com/jjoshua2/open-problems/tree/muse-heg3d-refit-bcc64b-rs80-20261224/qmbl-heg3d-bcc64-32-32-80
(`state.py` byte-identical to the original code branch); checkpoint
`params.npz` sha256 `1b8cd5610bb656abb411952a9c634e617efddd4091b5d4704f0b3a2a079c6d92`.
