# X-sc14-very-dense: very dense 14-electron 3D gas cells, rs 0.1 to 0.7

Prepared by an AI system (Grok Bot), research only, no upstream PR. Energies in microhartree per electron unless written as Ha/e.

Cells: HEG3D/sc_14_P_7_7 at rs 0.7, 0.6, 0.4, 0.3, 0.2, 0.1 (listed 2026 patunz VMC values).

Method: same pipeline as X-dense-3d-14-38 (branch hubbard-x-dense-3d-14-38-20261224). patunz's published SJB checkpoint of each cell (`/workspace/hubbard/heg/qmbl-heg2d/checkpoints/sc_14_P_7_7_<rs>.npz`) mapped by `vmc3.published` into the smooth periodic form of research/dress-3d (`start.py`, `ckpt/start14_<rs>.npz`; the rs 0.8 start reproduces dress-3d/data/start14_0.8.npz exactly). Refit with the checkpointed damped Newton method (`refit.py`): phase a = 14 rounds on pairs + backflow + charge shells (`ckpt/r14_<rs>_pa.npz`), phase b = 8 rounds with spin shells, three-electron field, orbital weights and flow (`ckpt/r14_<rs>_pb.npz`). Engine coordinates are in units of rs, so tau 0.05 gave acceptance 0.73 at every density; no overflow.

Warm start down the ladder: rs 0.7 from the X-dense-3d-14-38 rs 0.8 final (`ckpt/r14_0.7_w.npz`, 8 rounds, all terms) worked and is the best rs 0.7 state. The same warm start at rs 0.6 from the rs 0.7 phase-a state blew up (`ckpt/r14_0.6_w.log`).

Phase b (three-electron terms switched on from zero) blew up at rs 0.7 (fg, ft up to 350, acceptance 0.30) and at rs 0.1 (sd of the local energy 1.6 Ha/e); at rs 0.6 and 0.4 phase b did not beat phase a; at rs 0.3 and 0.2 it helped a little.

Chosen states: rs 0.7 `r14_0.7_w`, rs 0.6 `r14_0.6_pa`, rs 0.4 `r14_0.4_pa`, rs 0.3 `r14_0.3_pb`, rs 0.2 `r14_0.2_pb`, rs 0.1 `r14_0.1_pa`, packaged in `states/sc_14_P_7_7_<rs>/`.

Scripts: `start.py`, `train.sh`, `ladder.sh`, `refit.py`, `evaluate.py`, `package.py`, `state.py` + `jstate3.py` (verifier state), `checks/crowd.sh`, `verify/run.sh` (logpsi-check, then verifier v1.14.3 score, seed 1).
