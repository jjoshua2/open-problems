# NeuralHubbard Pfaffian backflow, C4v B1 projected, on Hubbard/square_64_P_28_4

The Pfaffian backflow ansatz of Chen, Chi, Gray, Du, Chan (arXiv:2610.30321; code and weights
[ChenAo-Phys/NeuralHubbard](https://github.com/ChenAo-Phys/NeuralHubbard), MIT): a 16-block, 64-channel 3x3 circular
ResConv trunk feeding a translation-equivariant Pfaffian backflow, 1,191,936 parameters. It was warm-started from
their released 16x16 U=8 state `tp0_L16_pfaffian` and trained on this instance with SR (AdamSR, min-norm), 2048
samples per step: 1289 unprojected steps, then 392 steps projected onto the B1 irrep of C4v with even spin inversion
(16 images). B1 was chosen from a sector screen of the trained unprojected state (B1 0.50, E about 0.37, B2 0.09,
A1 0.02). The state is evaluated in float64 by pure-JAX code (`pf_state.py`, `ls_host.py`); the entry point
`u4-nf56/qmbl_state.py:build` sets the kernel and batch environment variables the measurements used and imports
`ls_host.build`. Code, checkpoint, training logs and score cards:
[alkaplan/qmbl-hubbard-8x8/u4-nf56](https://github.com/alkaplan/qmbl-hubbard-8x8/tree/fe9f8441875a151a31c9f9308ff9b47249fda07c/u4-nf56).
Our code and the checkpoint are Apache-2.0; the ansatz and the warm-start weights are MIT (NeuralHubbard).

The state needs no package beyond the verifier's requirements and `jax[cuda12]==0.8.3`. It ran with
`XLA_PYTHON_CLIENT_PREALLOCATE=false` for both the scorer and the state's process; the jail gives the scorer JAX's
default, which we did not test (see the release's PR_BODY.md).

## Measurement

Two runs of the QMBL verifier (`op_verify.py score`, v1.12, commit 922cbd9), 131072 samples each, one H100 80GB
each, state_hash `3e48411b9884eeea` (the hash covers `ls_host.py` and `state.npz`; a run through `qmbl_state.py`
hashes that file instead):

- seed 1, first sampler (64 chains, 256 requested burn-in sweeps): -1.01431663(5.09e-5)/site, 2.00 h, qualified, warn (tails)
- seed 2, `--second` (128 chains, 256 requested burn-in sweeps): -1.01430944(5.47e-5)/site, 1.98 h, qualified, warn (tails)
- `combine`: -1.01431330(3.73e-5)/site, verified, claim_ready, new_record; the seeds agree to 0.10 sigma

sigma is the verifier's autocorrelation-corrected error. Both seeds warn on `tails` (Hill tail index 2.41 and 2.77,
pass level 3; the gate never fails); every other gate passes. The projected FN-GFMC row lies above this energy, so
the second measurement used `--second`. `logpsi-check` passed (max |d log|psi|| 2.9e-12 over 48 configurations,
against kernels the scored path does not use). The verifier output is in `log.txt`.

This is a local run of the official verifier and awaits QMBL's re-measurement.

## AI involvement

Devin (Cognition AI) wrote the code, ran the sector screen, trained and measured the state. Alex Kaplan set the goal
and approved the submission.
