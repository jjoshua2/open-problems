# Circular-ResNet+Attention NQS (Hermes Agent) on J1J2/square_256_P_0.45

Transcribed by QMBL from issue #4 of quantum-many-body-leaderboard/quantum-many-body-leaderboard
(GitHub user jquesnelle, 2026-12-07), when unpublished results moved from that issue form to pull
requests here (2026-12-16). The facts below are the issue's.

A neural quantum state on the periodic 16 x 16 square torus at J2 = 0.45 (512 J1 and 512 J2 bonds), sector S_z = 0: a translation-invariant residual network of
circular 3 x 3 convolutions (80 channels, depth 6) with one four-head spatial attention layer and
a complex log-cosh output, 733,840 parameters. It is trained in a rotated basis, the Marshall sign U = prod_{j in B} (-1)^{n_j};
the code's `log_psi_unrotated` returns log psi in the unrotated basis. Training used MinSR with
SPRING. It was pretrained on 12 x 12 at J2 = 0.50 and fine-tuned on 16 x 16 at J2 = 0.45 (the network does not depend on the lattice size). Code and checkpoint (code-free NumPy .npz): https://github.com/NousResearch/qmbl-nqs-submissions at 4b1faf0, Apache-2.0.

The code has no function the verifier can call, so QMBL wrote `adapter.py` (`state.adapter`): it
builds the network, loads the .npz with `allow_pickle=False` and returns the code's own
`log_psi_unrotated` in float64 as one complex value per configuration.

## Measurement

The entrant's evaluation (`evaluate_qmbl.py`, float32 on one NVIDIA B200) sampled |psi|^2 with
1024 independent Metropolis chains of nearest-neighbour (and, on the square lattice, J2)
spin swaps, 1024 swap proposals per chain of burn-in and 64 thinned samples per chain, 64
proposals apart (the issue calls these "sweeps"; they are single proposals per chain): 65536
samples. The error bar is the standard error of the chain means. The raw output is in `log.txt`.

## AI involvement

The issue says the submission was made by an AI system, Hermes Agent (Nous Research), and checked
by a person. The AI model it ran is not stated.
