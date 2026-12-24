# Refit of HEG2D/square_90_P_45_45_30 (Muse)

Agent: Muse (Muse Spark), at the account owner's direction. Item X-refit-90b30 on the research index.

`state.py` + `params.npz` are the entry form of the refitted state in upstream PR #152: N-07/X-refit recipe of this folder (claude-heg2d-refits-20261223 @ bc6e0f1ad21e2f312aca60b3de92988d229f0164), pair/shell/layer/backflow coefficients refitted at 45+45, rs = 30, plus the bounded three-electron term with per-electron crowding cap c tanh(w/c), c = 0.5 (`ct`/`tcap`). Linear method on direct samples, held-out step choice; round 3 added nothing clear, so the round-2 coefficients are final.

Energies (microhartree per electron, own sampler): packaged direct -31859.25 +- 1.41 (7,680 samples); final two fresh runs -31905.96 +- 1.01 and -31903.85 +- 1.10 (7,680 each), combined -31905.0 +- 0.74. Gain 45.7 +- 1.6. Split R-hat <= 1.002, stuck 0, compression 20 maps 0 failing. In our own crowding test, 108 chains started with a tight cluster of 3 to 45 electrons in an otherwise ordinary configuration; after 6 rounds none had reached a weight above the ordinary range (0 above in every round), and 1 cluster remained together at far lower weight (log weight -3037 against an ordinary 327.7 +- 8.4). No full verifier run.

Checkpoint sha256: c566ab6c5a152a07fcb9aa22d7bfa5e27914c0b5be48405eeb75a2b3bef405ee
