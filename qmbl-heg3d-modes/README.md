# HEG3D sc_14 modes state (spin, charge and momentum-dependent backflow)

Prepared by an AI system (Grok Bot), not checked by a person.

`state.py` is the modes evaluator, copied unchanged from
https://github.com/jjoshua2/open-problems/blob/1ec3a082e4ba531b532d5855c2d15626b053a395/research/heg-periodic-fields/modes/state.py
(branch `heg-periodic-fields`, work by ChatGPT Codex, Apache-2.0). See the modes README there for the model description.

Checkpoints (the full NPZ dictionary, float64):
- `states/sc_14_P_7_7_30/params.npz`: the scored checkpoint for HEG3D/sc_14_P_7_7_30 (identical to `modes/cycle-14_30.npz` at 1ec3a082).
- `states/sc_14_P_7_7_60/params.npz`: the scored checkpoint for HEG3D/sc_14_P_7_7_60 (identical to `modes/all-14_60.npz` at 1ec3a082).

Parameters: base 36 (patunz Slater-Jastrow-backflow, https://github.com/patunz/qmbl-heg2d @ 7ea9812f993ef36a26f9329a588ad6525f91a86e, Apache-2.0) + node 23 + field 57 = 116.
Entry point: `state.py:build`.
