# Disjoint fluid checks at rs = 31

Research sampling. D is Mobile, G is the corrected guide. P is the smooth partition.
The primary test compares D and G probabilities of q > 30N. All probability columns use units of 10⁻⁴.
Start and time split the D minus G contrast by broad minus narrow and early minus late.
Errors are one chain SE. Block gives the largest SE over common block lengths.

| Model | Twist | D | G | D − G | Block | Start | Time | Warnings |
|---|---|---:|---:|---:|---:|---:|---:|---|
| refit64 | all | 2.747 ± 0.377 | 3.185 ± 0.190 | -0.438 ± 0.422 | 0.417 | -0.545 ± 0.845 | 0.053 ± 0.816 | — |
| refit64 | 10 | 3.204 ± 0.536 | 2.878 ± 0.253 | 0.327 ± 0.593 | 0.623 | -1.379 ± 1.154 | -0.079 ± 1.263 | — |
| refit64 | 11 | 2.289 ± 0.531 | 3.492 ± 0.282 | -1.204 ± 0.601 | 0.554 | 0.289 ± 1.235 | 0.185 ± 1.033 | value >2 SE |
| refit128 | all | 2.111 ± 0.326 | 2.728 ± 0.176 | -0.618 ± 0.370 | 0.367 | 0.034 ± 0.746 | -0.045 ± 0.695 | — |
| refit128 | 10 | 1.729 ± 0.443 | 2.733 ± 0.276 | -1.003 ± 0.522 | 0.502 | 0.767 ± 1.046 | 0.616 ± 0.932 | — |
| refit128 | 11 | 2.492 ± 0.478 | 2.724 ± 0.218 | -0.232 ± 0.525 | 0.573 | -0.700 ± 1.065 | -0.706 ± 1.032 | — |
| flex128 | all | 2.263 ± 0.356 | 2.490 ± 0.183 | -0.227 ± 0.401 | 0.410 | 1.408 ± 0.806 | 0.841 ± 0.842 | — |
| flex128 | 10 | 2.238 ± 0.490 | 2.553 ± 0.259 | -0.315 ± 0.554 | 0.587 | 2.382 ± 1.110 | 0.672 ± 1.262 | start >2 SE |
| flex128 | 11 | 2.289 ± 0.518 | 2.427 ± 0.259 | -0.138 ± 0.579 | 0.593 | 0.434 ± 1.169 | 1.010 ± 1.117 | — |

## Equal twists in µHa/e

| Model | D energy | G energy | D − G | P energy | G balance | P balance |
|---|---:|---:|---:|---:|---:|---:|
| refit64 | -30969.013 ± 0.166 | -30968.863 ± 0.157 | -0.150 ± 0.229 | -30969.005 ± 0.143 | 0.400 ± 2.276 | 1.225 ± 2.162 |
| refit128 | -30956.639 ± 0.121 | -30956.524 ± 0.087 | -0.115 ± 0.149 | -30956.611 ± 0.104 | -0.752 ± 1.844 | 0.722 ± 1.689 |
| flex128 | -30956.616 ± 0.118 | -30956.859 ± 0.100 | 0.243 ± 0.154 | -30956.656 ± 0.102 | -1.384 ± 1.808 | -0.534 ± 1.496 |

## Visits and timing

| Model | D visits | D entries | Entries/s | Longest run | G visits | D / G seconds |
|---|---:|---:|---:|---:|---:|---:|
| refit64 | 108 | 78 | 0.0617 | 3 | 1382 | 1264 / 1255 |
| refit128 | 83 | 59 | 0.0168 | 4 | 1323 | 3516 / 3529 |
| flex128 | 89 | 57 | 0.0161 | 6 | 1101 | 3549 / 3625 |

Each arm saved 393,216 draws per model. Raw G visits follow a different law.
Warnings mark absolute tail contrasts above two chain SEs or missing empirical precision.
Sparse clustered visits can understate uncertainty. P reuses both arms.
Direct balance and its hard-tail component have divergent variance near regular simple nodes.
Keep those JSON errors descriptive. These diagnostics do not resolve a phase boundary.
