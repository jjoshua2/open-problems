# 181 electrons, stronger states: seven new entries, ready

All spins alike, fcc cell, rs 30, 40, 50, 60, 70, 80, 100. Each is a new pull request and a separate entry. #481 to #487 stay open and unchanged.

| instance | energy (µHa per electron) | open entry of ours | lower by | below the listed value | params.npz SHA-256 |
|---|---:|---|---:|---:|---|
| fcc_181_P_181_0_30 | -22526.07 ± 0.26 | #481 | 15.8 | 52.5 | 5c7aebf13591b07fefb2cf108713f2b00454b95fde25d38f7c3d0fc7331b9a45 |
| fcc_181_P_181_0_40 | -17583.90 ± 0.16 | #482 | 14.8 | 48.5 | 3bffef233ff15349ba9fc9afef8027cffb51d7033b74a0b9660778509a1bf2df |
| fcc_181_P_181_0_50 | -14439.07 ± 0.11 | #483 | 13.7 | 67.9 | 40fbcc2f36ec3253d37f3a94424efab17a9d3ab9476b01ad056ba94df24dc87f |
| fcc_181_P_181_0_60 | -12260.82 ± 0.09 | #484 | 12.5 | 42.8 | 48ee6fb163167c801600d567db37f0e7604c9c4f4a0cb72f820a2a589dc39c2c |
| fcc_181_P_181_0_70 | -10661.82 ± 0.11 | #485 | 12.1 | 52.1 | af02603c2a69ba13e4f7e78fd69c482b3107ad7ab50d7e4681fd62b6724f1a5c |
| fcc_181_P_181_0_80 | -9436.97 ± 0.05 | #486 | 11.4 | 35.8 | d923a22b8e8cd350c3fd2fa8194e10c0dfd6fc204a2667fe2b86f4bcc5204aa5 |
| fcc_181_P_181_0_100 | -7682.48 ± 0.04 | #487 | 10.3 | 31.3 | 7c867af1e999a4e0a6b6c047d6c034b28c3d0af0e4931f27358b2f6f646685bd |

**Checks.** 16,384 samples each from our own sampler, in two runs: one from the walkers of the training, one from uniform random positions. The two agree at every density (1.5 combined errors apart at most, at rs 70). `logpsi-check` passes. Crowded starts leave nothing hidden. All spins are alike, so the unsettled spins behind #576 and #577 can't happen here.

**Not done.** No full verifier run, neither the unmodified one nor our faster code. Every text says so.

**Code and weights.** Branch `claude-rounds-fcc-polarized-20261225`, commit 40c5cf385eb323b199af69e51f335b5f293e9f63. All seven files were downloaded from GitHub and match their SHA-256. The metadata passes the repository's schema. `ai_model` says "Claude", and the command puts in the name that M types.

Newest pull request upstream when written: #659. Nobody else has an open entry on these cells.
