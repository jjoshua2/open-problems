# 137 electrons, stronger states: two new entries, ready

All spins alike, fcc cell. Each is a new pull request and a separate entry. #262 and #264 stay open and unchanged.

| instance | energy (µHa per electron) | open entry of ours | lower by | below the listed value | params.npz SHA-256 |
|---|---:|---|---:|---:|---|
| fcc_137_P_137_0_30 | -22534.46 ± 0.44 | #262 | 15.9 | 54.2 | c8235386a1502d18c826123d93f66572293ad22fa5bdc08e40418734d1d1b25f |
| fcc_137_P_137_0_50 | -14443.55 ± 0.20 | #264 | 13.9 | 68.1 | 6610c9543ec598f639f365185c19101a345d70837508f3f0254e5733c1916411 |


**Checks.** One run each of our own sampler, 8,192 samples from uniform random positions. `logpsi-check` passes. Crowded starts leave nothing hidden (a shorter test at rs 30). No spin order to settle.

**Not done.** No verifier run of any kind, and every text says so. No second measurement from another start, unlike the 181-electron entries.

**Code and weights.** Branch `claude-rounds-fcc-polarized-20261225`, commit 63751f493e5952d7d8028274e89170c1279264ad. Both files were downloaded from GitHub and match their SHA-256. The metadata passes the repository's schema. `ai_model` says "Claude", and the command puts in the name that M types.
