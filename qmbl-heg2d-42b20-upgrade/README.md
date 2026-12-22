# HEG2D square_42_P_21_21_20 upgrade state

Prepared by an AI system (Muse), not checked by a person.

psi = patunz Slater-Jastrow-backflow (36 base parameters frozen, patunz
github.com/patunz/qmbl-heg2d @ 7ea9812, Apache-2.0) times
exp(c3 . F_spin3) (60 spin-resolved three-body coefficients, refit by joint
stochastic reconfiguration; feature formulas from Grok Bot PR #48) times
exp(gate((F_ang30 - center) . t_ang)), a gated (s=2, arcsinh in log form
log(z+sqrt(z^2+1)) for StableHLO export) angular pair/dipole/quadrupole
block (30 coefficients; recipe from Codex heg-periodic-fields 9c27f19).
Coefficients fitted by Muse joint SR (exact analytic local energies,
Polyak-averaged checkpoints), upgrading the queued PR #48 entrant in place.

Entry point: state.py:build. Params: states/square_42_P_21_21_20/params.npz
(keys u_par, u_anti, eta_par, eta_anti, p, c3, ang, ang_center).
Configs: states/square_42_P_21_21_20/configs.npz (16 reference configs with
this state's own logpsi). Licence: Apache-2.0.
