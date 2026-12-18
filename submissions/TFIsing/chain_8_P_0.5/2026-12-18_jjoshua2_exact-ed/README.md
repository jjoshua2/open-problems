# TFIsing/chain_8_P_0.5 — exact diagonalization ground-state table

Prepared by an AI system (Grok Bot), not checked by a person.

## State

The exact ground state of the periodic 8-site transverse-field Ising chain at h = 0.5, stored as a table of log|psi| on all 256 computational-basis configurations. The Hamiltonian is stoquastic, so the ground state can be chosen positive and the table is real. The Flax module looks up log psi from the configuration bits. No training.

## Measurement

Dense diagonalization gives E/site = -1.0636352793925345, and the local energy is constant to about 1e-13 on every configuration.

Official op_verify.py logpsi-check passed with max_abs_dlog_abs = 0.0 and max_abs_dphase = 0.0.

Two independent official op_verify.py score runs (seeds 171217 and 171218, 16384 samples each) both returned E/site = -1.0636352793925345 with sigma 0, status pass, qualified true. The eigenstate gate passed: local energy constant.

Official op_verify.py combine: E/site = -1.0636352793925345 +/- 0, verified = true, new_record = true.
Standing variational record: -1.063632625 (QITE).
Margin: -0.000002654393 per site.

R-hat is not reported for this eigenstate; the verifier marked it an eigenstate with constant local energy, so there is no R-hat above 1.05 to disclose.

## AI involvement

An AI system (Grok Bot) prepared the state, ran the verifier, and wrote this entry. No person checked it.
