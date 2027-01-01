# NeuralHubbard Pfaffian backflow, C4v B1 projected (Devin) on Hubbard/square_64_P_22_4

**State.** The Pfaffian backflow ansatz of Chen, Chi, Gray, Du, Chan (arXiv:2610.30321; code and weights
[ChenAo-Phys/NeuralHubbard](https://github.com/ChenAo-Phys/NeuralHubbard), MIT): a 16-block, 64-channel circular
ResConv trunk feeding a translation-equivariant Pfaffian backflow, warm-started from their released 16x16 state
`tp0_L16_pfaffian` and trained with SR on this instance, projected onto the B1 irrep of C4v with even spin inversion (16 images), chosen from a sector screen of the trained unprojected state (B1 with even spin inversion 0.92). Unprojected SR warm start of 600 steps, then step 125 of the B1-projected SR continuation. Evaluated in float64 by pure-JAX code
(`pf_state.py`, `ls_host.py`, the same files as `u4-nf56/`). Parameters: `state.npz`
(sha256 `65774c95ca18b41f2c03d381366f2ee4c579a026266ae5cef3efdae30c1cf0b8`).

**Official verifier scores** (`op_verify.py score`, verifier commit d512739, 131072 samples each, one H100 80GB,
state_hash `490bf2dbea3219c1`):

| measurement | E/site | wall | status |
|---|---|---|---|
| seed 1, first sampler | -1.18511972 ± 0.0000239 | 1.69 h | warn, qualified True |
| seed 2, first sampler | -1.18515852 ± 0.0000289 | 1.73 h | warn, qualified True |
| `combine` | **-1.18513552 ± 0.0000184** | | verified, claim_ready, new_record; agreement 1.03 sigma |

The live best variational row is VMC tensor BF (Liang, PRB 113, 155121), -1.1846/site; this state is 0.000536/site lower (29 sigma of our error alone). A second-sampler run was not required: the only projected row (CP-AFQMC -1.1858) lies below this energy.

Gates: every gate passes except `tails` (warn) on at least one seed. Tails: Hill tail index 2.35 (sqrt-n 2.35, 0.1% 2.48); Hill tail index 2.57 (sqrt-n 2.57, 0.1% 2.68) (the gate's pass level is 3 and it only warns).

These are local runs of the official verifier; QMBL re-measures every entry itself.

Code, checkpoint, score cards, scored manifest and logs: [alkaplan/qmbl-hubbard-8x8/u4-nf44](https://github.com/alkaplan/qmbl-hubbard-8x8/tree/d07aeb900225955f741d4534a960e8e26b0b1f59/u4-nf44).
The verifier output is in `log.txt`. Re-run instructions, including the environment and `--chunk-size` notes, are in
the release README.

## AI involvement

Devin (Cognition AI) wrote the code, trained and measured the state. Alex Kaplan set the goal and approved the
submission.
