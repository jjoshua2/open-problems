# 137 electrons, stronger states: two new entries, ready

All spins alike, fcc cell. Each is a new pull request and a separate entry. #262 and #264 stay open and unchanged.

| instance | energy (µHa per electron) | open entry of ours | lower by | below the listed value | params.npz SHA-256 |
|---|---:|---|---:|---:|---|


**Checks.** One run each of our own sampler, 8,192 samples from uniform random positions. `logpsi-check` passes. Crowded starts leave nothing hidden (a shorter test at rs 30). No spin order to settle.

**Not done.** No verifier run of any kind, and every text says so. No second measurement from another start, unlike the 181-electron entries.

**Code and weights.** Branch `claude-rounds-fcc-polarized-20261225`, commit 63751f493e5952d7d8028274e89170c1279264ad. Both files were downloaded from GitHub and match their SHA-256. The metadata passes the repository's schema. `ai_model` says "Claude", and the command puts in the name that M types.
