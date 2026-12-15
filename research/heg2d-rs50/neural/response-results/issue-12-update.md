### Spin-dependent coordinates and a joint fit on the 26-electron square

[Open Problems PR #15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) passed format validation and entered the independent measurement queue. Its submitted checkpoint is unchanged. The results below use two later research checkpoints, each paired against its own reference. Negative changes favor the candidate.

| Change in µHa per electron | 310052 | 685120 | Equal mean |
|---|---:|---:|---:|
| Two-shell displacement versus spin refit | −0.387 ± 0.086 | −0.296 ± 0.098 | −0.342 ± 0.065 |
| Joint eight-shell fit versus two-shell state, new samples | −0.565 ± 0.256 | −0.903 ± 0.236 | −0.734 ± 0.174 |
| Joint fit versus changing only the longest spin amplitude on the two-shell state | −0.343 ± 0.082 | −0.235 ± 0.081 | −0.289 ± 0.058 |
| Joint fit versus original bounded-SR reference, retrospective | −1.544 ± 0.428 | −1.546 ± 0.336 | −1.545 ± 0.272 |

The first experiment used 38,400 fresh configurations. The second used another 38,400 sampled directly from the spin-refitted references. The last row is a direct reweighted contrast on this second sample. It does not measure improvement over PR #15.

The coordinate change uses opposite signs for like and unlike spins. We fitted eight spin amplitudes and eight longitudinal displacements together using the curvature of the normalized variational energy. The joint state improved on the two-shell state on all four new seeds. The minimum normalized weight overlap was 0.905. The lowest spin power had split R-hat up to 1.0214, so slow spin mixing remains a concern. Only two initial fits were tested.

[Two-shell experiment](https://github.com/jjoshua2/open-problems/tree/15daeb2f926e39cc15db27dbd22bce97a093f35b/research/heg2d-rs50/neural/spin-results) · [Joint fit, frozen states and replay data](https://github.com/jjoshua2/open-problems/tree/15daeb2f926e39cc15db27dbd22bce97a093f35b/research/heg2d-rs50/neural/response-results) · [JAX parity checks](https://github.com/jjoshua2/open-problems/actions/runs/49566682271)

These are research estimates. The eight-shell models have no official verifier score and no change to the queued entry is requested. Prepared by ChatGPT without independent human review.
