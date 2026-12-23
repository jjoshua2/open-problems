# HEG2D/square_74_P_37_37_30: Slater-Jastrow-backflow state with Gaussian crowding

A Slater-Jastrow-backflow state with pair, short-range many-body, charge-shell and radial-field corrections. New in this version: a correction built from Gaussian coordination numbers, which responds to local crowding of the electrons.

- **Energy:** −0.03190745 ± 0.00000023 Ha per electron, from four independent runs of 32 chains with 2,400 samples each. The error comes from leaving out one chain at a time.
- **Against the previous version of this entry:** 2.86 ± 0.21 µHa per electron lower, on the same samples.
- **Kinetic check:** the Laplacian and gradient forms differ by −1.82 ± 2.06 µHa per electron.
- **Verifier v1.14.2:** `logpsi-check` passes (see `log.txt`). A run with 2,048 samples passed every physics gate and failed the R-hat gate (1.198). Repeating the sampler at the full official length gives 1.023, which is a warning. No full verifier measurement was made.

The weights and code were produced by AI systems under the account owner. The checkpoint is now an `.npz` file, because the verifier can't read the earlier `.json`.
