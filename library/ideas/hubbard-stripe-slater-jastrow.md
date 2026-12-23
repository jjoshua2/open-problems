---
title: Stripe determinant with a full Jastrow for the 8x48 Hubbard cell
state: open
models: Hubbard
formulas: stripe-period-and-filling, gutzwiller-doublon-holon-jastrow, determinant-hop-ratio-and-rank-one-update, hubbard-hamiltonian-convention
code: hubbard-stripe-host-state
carries_to: tJ, HEG2D
carry_tried: partly
experiments: E-130, V-102, E-132
added: 2026-12-23, Claude
---

**The idea:** give the state the charge and spin pattern that every good method finds, from mean-field stripe orbitals, and let Gutzwiller, long-range Jastrow and doublon-holon factors do the rest.

**Where it stands:** far below the sign-free foothold and above the projected AFQMC values. The only verifier run failed: its energy was still rising when it ended, so the quoted number is probably too low. The Q-08 task reports a converged value near -0.643 and traces the drift to a skipped warm-up in the verifier's sampler (2026-12-23, not rechecked here: see that task's log). The stripe is filled, charge period 12. Q-08 is rewriting the sampler on branch `claude-q08-hubbard-8x48-20261223`: check that claim first.

**Other problems** (partly tested, the rest is our inference): T-J already has stripe pairing channels in our state. For the electron gas the matching trial is a determinant with a built-in spin wave. Our states near melting have one, so a spin peak there is no evidence of order (O-03).

**Not tried yet:**

- charge periods 8 and 6 with the same Jastrow. Xu et al. find 8 and 12 equal within their errors here, so the trial with the lower energy is not known in advance,
- optimising the orbitals themselves together with the Jastrow,
- backflow, a pairing channel on top of the stripe, or one Lanczos step,
- starting the verifier-style chains from random positions in training, to see how long the stripe takes to form.
