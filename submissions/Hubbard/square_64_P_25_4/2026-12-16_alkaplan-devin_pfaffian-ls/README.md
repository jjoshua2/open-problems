# NeuralHubbard Pfaffian backflow + one Lanczos step, on Hubbard/square_64_P_25_4

The Pfaffian backflow ansatz of Chen, Chi, Gray, Du, Chan (arXiv:2610.30321; code and weights
[ChenAo-Phys/NeuralHubbard](https://github.com/ChenAo-Phys/NeuralHubbard), MIT) with a 4-block, 64-channel 3x3
circular ResConv trunk feeding a translation-equivariant Pfaffian backflow (303,104 parameters), plus one exact
Lanczos step, `psi_LS = (1 + alpha H) psi` with `alpha = 0.0158593`. A 16-block network was warm-started from their
released 16x16 U=8 state `tp0_L16_pfaffian` and trained on this instance with SR (AdamSR, min-norm): 600 steps at 2048
samples and 75 at 4096, unprojected. The 4-block trunk is its blocks 0, 5, 10, 15 (W rescaled by 5/17), retrained for
1150 SR steps at 2048 samples; the short trunk is what lets `psi_LS` be scored inside 4 h. No symmetry projection:
the trained state already had 0.996 of its weight in A1 spin-odd. `psi_LS` is one pure-JAX float64 function
(`ls_fast.py`, `pf_fast.py`, `pf_state.py`); the entry point `u4-nf50/qmbl_state.py:build` sets the batch
environment variables the measurements used and imports `ls_fast.build`. Code, checkpoint, training logs and score
cards: [alkaplan/qmbl-hubbard-8x8/u4-nf50](https://github.com/alkaplan/qmbl-hubbard-8x8/tree/4440c4b9d9349f334367bc055375c724a43eb431/u4-nf50).
Our code and the checkpoint are Apache-2.0; the ansatz and the warm-start weights are MIT (NeuralHubbard).

The state needs no package beyond the verifier's requirements and `jax[cuda12]==0.8.3`. The measurements used
`--chunk-size 512` (`CHUNK_SIZE=512` for maintainer/remeasure.sh) and `XLA_PYTHON_CLIENT_PREALLOCATE=false`
for the scorer; the jail gives the scorer JAX's default, which we did not run a full measurement with (see the
release's PR_BODY.md).

## Measurement

Two runs of the QMBL verifier (`op_verify.py score`, v1.13, commit d512739), 131072 samples each, one H100 80GB
each, state_hash `2befe0c159cdf938` (for a jax state the hash covers the parameters only, so a run through
`qmbl_state.py` gives the same hash):

- seed 1, first sampler (64 chains, 256 requested burn-in sweeps): -1.13073625(2.20e-5)/site, 2.82 h, qualified, warn (tails)
- seed 2, `--second` (128 chains, 256 requested burn-in sweeps): -1.13073820(2.26e-5)/site, 2.76 h, qualified, warn (tails)
- `combine`: -1.13073720(1.58e-5)/site, verified, claim_ready, new_record; the seeds agree to 0.06 sigma

sigma is the verifier's autocorrelation-corrected error. Both seeds warn on `tails` (Hill tail index 3.00 and 2.81,
the gate passes above 3 and never fails); every other gate passes. The combined value is 0.000257/site below the
VAFQMC row -1.13048(8), 3.15 sigma including that row's error. The projected FN-GFMC row lies above this energy, so
the second measurement used `--second`. `logpsi-check` passed (max |d log|psi|| 2.1e-11 over 48 configurations,
against code the scored path does not use), also through `qmbl_state.py` inside maintainer/jail.sh. The verifier
output is in `log.txt`.

This is a local run of the official verifier and awaits QMBL's re-measurement.

## AI involvement

Devin (Cognition AI) wrote the code, ran the sector screen, trained and measured the state. Alex Kaplan set the goal.
