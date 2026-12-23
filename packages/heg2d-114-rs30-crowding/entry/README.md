# HEG2D/square_114_P_57_57_30: Slater-Jastrow-backflow state with Gaussian crowding

A Slater-Jastrow-backflow state with pair, short-range many-body, charge-shell and radial-field corrections, and a correction built from Gaussian coordination numbers. The state is the one this entry already had. Only the weight file changed, from `.json` to `.npz`, because the verifier can't read the earlier file.

- **Energy:** −0.03189357 ± 0.00000042 Ha per electron, from two independent runs of 32 chains with 1,600 samples each. The error comes from leaving out one chain at a time. The entry stated −0.03189605 ± 0.00000242 before, from 512 samples.
- **Kinetic check:** the Laplacian and gradient forms differ by −3.87 ± 3.31 µHa per electron.
- **Verifier v1.14.2:** `logpsi-check` passes (see `log.txt`). All 9 physics gates pass in a run with 64 samples. No full verifier measurement was made.

The weights and code were produced by AI systems under the account owner.
