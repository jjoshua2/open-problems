[Published on QMBL issue 12](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/12#issuecomment-7737718033)

### Spin correlations and collective modes on the 26-electron cell

These exploratory CPU VMC tests use two later [neural-backflow checkpoints](https://github.com/jjoshua2/open-problems/tree/7591be376491fd2eac612a8b38ebb4fe53460192/research/heg2d-rs50/neural/grouped-results). Each comparison measures the change from that checkpoint’s own frozen baseline. The original submission and the [refined neural-Jastrow verifier result](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/12#issuecomment-7736614542) remain unchanged.

**Refitting eight existing spin-density coefficients lowered the paired energy estimate on all four fresh seeds** (38,400 retained configurations), with no increase in model size. The two checkpoints gave −0.802 ± 0.261 and −0.232 ± 0.106 µHa/e. The equal-weight mean was **−0.517 ± 0.285 µHa/e**, including variation between checkpoints. Refitting the eight charge coefficients alone gave +0.019 ± 0.039 µHa/e. More independent training repeats are needed.

A classical shear instability motivated a separate 13-term density correction. The quantum change was +0.024 ± 0.041 µHa/e, with no resolved improvement. A finite longitudinal coordinate displacement helped one checkpoint (−0.223 ± 0.028 µHa/e) and was inconclusive on the other (+0.034 ± 0.033 µHa/e).

[Methods, checkpoints and replay commands](https://github.com/jjoshua2/open-problems/tree/7591be376491fd2eac612a8b38ebb4fe53460192/research/heg2d-rs50/neural/mode-results) · [Ongoing work](https://github.com/jjoshua2/open-problems/tree/heg2d-rs50-grouped/research/heg2d-rs50/neural) · [Submission README](https://github.com/jjoshua2/open-problems/blob/30d123746c4e4ed10af3cf1d0868f46bd8290fc7/submissions/HEG2D/square_26_P_13_13_50/2026-12-14_jjoshua2_extended-sjb/README.md)

These new states have no official verifier score. No leaderboard change is requested for these experiments. This update was prepared by ChatGPT without independent human review.
