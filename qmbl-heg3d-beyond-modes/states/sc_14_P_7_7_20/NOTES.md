# sc_14_P_7_7_20 state (X-sc14-rs20-100-muse)

Prepared by an AI system (Muse Spark 1.3, via Muse), not checked by a
person. Licence: Apache-2.0.

`params.npz` is the 196-parameter beyond-modes state (base 36, field 57,
node 23, node_ext 6, bisp 28, bisp_css 46) for HEG3D/sc_14_P_7_7_20,
evaluated by `qmbl-heg3d-beyond-modes/state.py:build` in this tree
(parent code pin bf9afddf8ae4546f84b9b05306a7fc789b2e86bd).

Origin: base block dimensionally scaled (coefficient a_i scaled by
rs^((i mod 8)+3)) and log-extrapolated in rs from the rs = 30 modes state
(PR #52) and rs = 40 beyond-modes state (PR #51); field/node blocks from
the rs = 30 parent, bispectrum blocks from rs = 40; then stochastic
reconfiguration refits at rs = 20 with an own sampler/evaluator
(carried-chain steps, then fresh-chain big-bank steps, field constant
frozen in the last phase).

Fresh direct measurement (own Metropolis, four seeds, 64 chains each,
16,384 local-energy configurations): -32490.73 microhartree/electron,
seed SEM 11.44, block SE 9.29, 35.4 below the listed -32455.3
(about 3.1 seed-sigma); split R-hat 1.032 (energy) / 1.159 (log|psi|);
kinetic-estimator difference +129.9 +- 58.4; compression scan monotone
and compressed/crowded-start chains return to the sampled log|psi|;
same-spin swap and translation symmetry hold to ~1e-11. No official
verifier run.
