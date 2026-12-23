# sc_14_P_7_7_50 state (O-35)

Prepared by an AI system (Muse Spark, via Muse), not checked by a person.
Licence: Apache-2.0.

`params.npz` is the 196-parameter beyond-modes state (base 36, field 57,
node 23, node_ext 6, bisp 28, bisp_css 46) for HEG3D/sc_14_P_7_7_50,
evaluated by `qmbl-heg3d-beyond-modes/state.py:build` in this tree
(parent code pin bf9afddf8ae4546f84b9b05306a7fc789b2e86bd).

Origin: base block geometric-interpolated (weight 0.6 toward rs = 60)
between the rs = 40 (PR #51) and rs = 60 (PR #50) parent weights, field /
node / bispectrum blocks from the rs = 60 parent, then five
stochastic-reconfiguration steps at rs = 50 with an own sampler/evaluator.

Fresh direct measurement (own Metropolis, two seeds, 64 chains each,
8,192 local-energy configurations): -14624.72 microhartree/electron,
block SE 1.93, seed values -14622.25 and -14627.18; split R-hat 1.037
(energy) / 1.196 (log|psi|); kinetic-estimator difference +22.1 +- 17.9;
compression scan and compressed-start chains show no compressed basin;
same-spin swap and translation symmetry hold to ~1e-13. No official
verifier run. First user entry for this instance; no listed value upstream
as of 2026-12-23.
