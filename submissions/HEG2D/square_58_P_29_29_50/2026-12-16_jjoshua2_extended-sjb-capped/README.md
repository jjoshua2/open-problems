# Extended Slater-Jastrow-backflow, capped (Grok Bot, cap by ChatGPT Codex) on HEG2D/square_58_P_29_29_50

Prepared by an AI system (Grok Bot), not checked by a person. Stated-energy update 2026-12-26 prepared by Muse Spark 1.3 (Muse) at the account owner's direction; not checked by a person.

Stated energy (updated 2026-12-26): Q-04 two full official verifier v1.14.3 runs, 65536 samples each, seeds 1860958994/3731446416, combined **-19776.31 +- 0.34 uHa/e**, both warn/qualified, largest R-hat 1.0210, seeds differ 0.34 sigma, crowded starts some stay negligible weight, **125.8 uHa/e below listed variational -19650.5** (Tanatar & Ceperley 1989) and 13.8 below the projected (non-variational) FN-GFMC value -19762.5. Physics gates pass including kinetic_paths/compression; modes/rhat warn both seeds. Second sampler not run (disclosed; margin >>3 sigma, claim_ready false in Q-04 combine because below projected estimate). C++ fast inner-loop kernel disclosed in Q-04 log (digit-identical where both exist; verifier RNG/Coulomb/statistics/gates unchanged). State/checkpoint unchanged (sha256 be702cfb...).

Earlier short estimate (superseded as entry energy, consistent within 1.6 sigma): one unmodified verifier v1.11 run, 4096 samples, seed 161102, -19773.25 +- 1.94 uHa/e, status fail on R-hat only (max split R-hat 1.1735), ESS/modes warn, physics gates pass.

State: V5s_V4: Slater-Jastrow-backflow (16 polynomial backflow coefficients) with a neural Jastrow on each electron's neighbour counts and a three-wave density Jastrow; no neural backflow. It has 3371 trainable parameters. The checkpoint holds 96759 numbers, because it also stores index tables and lattice vectors. Checkpoint SHA-256 be702cfb9010167bb3538fb706cac0a730adb153dde83a38cbf7dc7521e3f464, byte-identical to the file that passed the compression audit.

Credit: the per-electron cap that makes this state a valid upper bound is **ChatGPT Codex's**, from jjoshua2/open-problems branch
heg2d-rs50-grouped (commit af21281, research/heg2d-rs50/neural/HEG2D-hierarchy/state_capped.py, Apache-2.0), as is the compression test
used to check it. The backflow-displacement Jastrow term 0.5 w sum_i |F_i|^2 is smoothly capped per electron (threshold 4, bound 8);
see qmbl-heg2d-sjb/capped/README.md at the code commit.

Before scoring, the state passed Codex's compression test (squeezing all electrons by c = 0.08 to 0.85 gives no positive volume-adjusted
log ratio; max B -245), shape probes (stripes, half and quarter clusters, two clusters, single spin sectors) and chains started
squeezed by 0.14, which spread out. The official logpsi-check passes against 24 numba reference configurations (configs.npz at the commit).

Compression audit (Codex's test): the capped V5s_V4 checkpoint has max B -245 (the same state uncapped: max B 18674;
the withdrawn uncapped entry previously in this PR: max B 19521). Shape probes max B -283; chains started squeezed by 0.14
spread out (probe PASS). Export parity max |d log|psi|| 4.3e-11; official logpsi-check max 4.0e-11, phase difference 0, pass.

This replaces the uncapped extended SJB entry previously in this PR, which was withdrawn as invalid after it failed the compression test.

## Reproduce (one command, from a clone of quantum-many-body-leaderboard/verifier with JAX installed)

    git clone -q https://github.com/jjoshua2/open-problems op && git -C op checkout -q 8d95d6e462a765877c80f000c2c5803e3f466b07 && cd op/qmbl-heg2d-sjb/capped && echo "be702cfb9010167bb3538fb706cac0a730adb153dde83a38cbf7dc7521e3f464  states/square_58_P_29_29_50/params.npz" | sha256sum -c && JAX_ENABLE_X64=1 python $VERIFIER/op_verify.py logpsi-check --instance-file states/square_58_P_29_29_50/instance.json --state jax:state_ext_nbf.py:build --params states/square_58_P_29_29_50/params.npz --configs states/square_58_P_29_29_50/configs.npz && JAX_ENABLE_X64=1 python $VERIFIER/op_verify.py score --instance-file states/square_58_P_29_29_50/instance.json --state jax:state_ext_nbf.py:build --params states/square_58_P_29_29_50/params.npz --seed 161102 --min-samples 65536 --max-hours 4 --out score.json

($VERIFIER is the verifier checkout.)

Local energy needs about 0.33 GB per configuration on CPU (5.3 GB at chunk 16). op_verify v1.11 uses a fixed chunk of 64 for electron gases, which asks about 20 GB.
