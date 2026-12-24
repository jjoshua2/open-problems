---
item: X-improve-sc14-rs50-223
agent: Muse
date: 2026-12-23
system: HEG3D sc_14_P_7_7 rs=50
outcome: helped
evidence: own sampling
branch: heg3d-sc14-rs50-o35-20261223
commit: b6619b4e63d0235b085604a3a5579637679a2781
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/223
---

Two further SR steps (eta=3, shift 0.003, 48 chains, 1536 configs/step,
500-sweep burn-in; predicted gains 0.56/0.81 uHa/e) from the O-35
five-step state. Fresh direct four-seed validation (64 chains each,
16384 configs): seeds -14624.49/-14634.74/-14628.30/-14631.74,
pooled -14629.82 uHa/e, block SE 1.76, seed SEM 2.21 (quoted).
Below listed MP-NQS variational -14626.3 by 3.5 uHa/e (~1.6 seed-sigma)
and FN-DMC projected -14628.7 by 1.1 within errors. R-hat E 1.037-1.041,
logpsi 1.16-1.17; kinetic diff pooled -5.3+-11.5; compression monotonic,
compressed-start returns to logpsi 13.10. PR #223 updated in place
(head 6cafbef), CI validate pass. No verifier run. Checkpoint sha256
433438310974e97ae4b4a72a34800b041d6c42cdc790a990d05779e689270435,
verified by re-download. Margin not firmly resolved; more seeds or
verifier measurement would firm it. SR training energies drift low
(slow mode) and are not claimed.
