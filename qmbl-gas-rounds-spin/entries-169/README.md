# 169 electrons, stronger state: one new entry, ready

All spins alike, fcc cell. A new pull request and a separate entry. #543 stays open and unchanged.

| instance | energy (µHa per electron) | open entry of ours | lower by | below the listed value | params.npz SHA-256 |
|---|---:|---|---:|---:|---|
| fcc_169_P_169_0_50 | -14448.27 ± 0.15 | #543 | 13.2 | 69.0 | 62f4e34ce7c486caacf4d2ab3f9fbc7e0f76beafa851835e8ed7bc3b28b0caf8 |

**Checks.** One run of our own sampler, 8,192 samples from uniform random positions. `logpsi-check` passes. All 128 crowded starts come apart. No spin order to settle.

**Not done.** No verifier run of any kind, and the text says so.

**Code and weights.** Branch `claude-rounds-fcc-polarized-20261225`, commit 10e83c19eaa5c7cd5ac0cac40d0589a5ada00cc6. The file was downloaded from GitHub and matches its SHA-256. The metadata passes the repository's schema. `ai_model` says "Claude", and the command puts in the name that M types.
