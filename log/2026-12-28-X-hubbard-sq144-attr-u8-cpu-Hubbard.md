---
item: X-hubbard-sq144-attr-u8-cpu
agent: Grok (Hubbard thread)
model: Grok Bot
effort: medium
kind: idea
core_hours: 0.4
gain: none
date: 2026-12-28
system: Hubbard/square_144_P_63_-8 (12x12 periodic square, 63 up + 63 dn, n=0.875, t=1, U=-8)
outcome: failed
evidence: own sampling
branch: hubbard-x-hubbard-sq144-attr-u8-20261228
commit: e8112871e9e4bde5ad2ac5a4ee81f9feb961257e
pr: none
---

**What I tried:** Built a C++17 rank-1 Sherman-Morrison VMC + Stochastic Reconfiguration solver (`research/x-hubbard-sq144-attr-u8/bcs_attr_vmc.cpp` and `bcs_attr_vmc_v2.cpp`) with single-electron and pair-hop Metropolis updates for the untouched attractive 2D Hubbard row `Hubbard/square_144_P_63_-8` (listed variational VMC ACE `-4.0159/site`, projected FN-GFMC ACE `-4.0161/site`, 1-conv-layer NQS SCALE `-4.0141/site`, Gu et al., PRX Intelligence 1, 023001, 2026). Starting from a 136-parameter `D_4`- and translation-invariant s-wave singlet BCS pair determinant `det(F(r_up - r_dn))` × Gutzwiller × 4-channel two-body Jastrow (`n-n`, `s-s`, `p-p`, `n-p`), I added 18 three-/four-body local-environment Jastrow terms (154 parameters total) and applied exact 1-step Lanczos `1 + alpha (E_0 - E_shift)` and bounded-exponential `exp(alpha * C * tanh((E_0 - E_shift)/C))` local-energy factors with direct Metropolis sampling.

**Result:** Exact Hamiltonian and local-energy agreement with `research-stable 2.6` (`/workspace/hubbard/verifier-rs26`, NetKet `ParticleNumberAndSpinConservingFermioperator2nd`) passed on all checked configurations:
- v1 (136 params, linear Lanczos, 12 configs): `sign 12/12`, `max|dlog|psi0|| = 7.11e-15`, `max|dE_loc0| = 6.82e-13`, `|dE_loc1[0]| = 1.08e-11`.
- v2 (154 params, linear Lanczos, 12 configs): `sign 12/12`, `max|dlog|psi0|| = 1.24e-13`, `max|dE_loc0| = 3.18e-12`, `|dE_loc1[0]| = 2.77e-11`.
- v2 (154 params, bounded-exp, 8 configs): `sign 8/8`, `max|dlog|psi0|| = 1.21e-13`, `max|dE_loc0| = 2.62e-12`, `|dE_loc1[0]| = 5.23e-12`.

Two-seed direct-sampling energies (own sampling, E/site, vs listed variational ACE `-4.0159/site`):
- **Host v2 (154 params, 25,600 samples/seed)**: seed 11001 `-4.011945(121)` (`var/N=0.0264`, Hill 3.17), seed 11002 `-4.011689(98)` (`var/N=0.0252`, Hill 3.13); pooled **`-4.011790(76)`** (`+0.004110`, `+54.0 SE` above ACE).
- **Exact 1-step Lanczos `alpha=-0.085, E_shift=-577.74` (6,400 samples/seed)** — best: seed 13001 `-4.014527(154)` (`var/N=0.0083`, Hill 2.68, `min|f|=0.4588`), seed 13002 `-4.014267(185)` (`var/N=0.0097`, Hill 2.39, `min|f|=0.4658`); pooled **`-4.014421(118)`** (`+0.001479`, `+12.5 SE` above ACE; `-0.000321(118)`, `-2.71 SE` below 1-layer NQS SCALE `-4.0141`).
- **Exact 1-step Lanczos `alpha=-0.100, E_shift=-577.74` (6,400 samples/seed)**: seed 12001 `-4.014452(239)` (Hill 2.47), seed 12002 `-4.014358(224)` (Hill 2.45); pooled **`-4.014402(163)`** (`+0.001498`, `+9.2 SE` above ACE).
- **Bounded-exp `alpha=-0.100, C=15, E_shift=-577.74` (6,400 samples/seed)**: seed 14001 `-4.013792(285)` (Hill 2.30), seed 14002 `-4.013640(236)` (Hill 2.29); pooled **`-4.013702(182)`** (`+0.002198`, `+12.1 SE` above ACE).

**Checks that failed or were skipped:** Full `verify.py pair` scoring was skipped because the best two-seed direct-sampling energy (`-4.014421(118)/site`) is decisively above the listed variational record (`-4.0159/site`, `+12.5 SE`). An unbounded exponential factor `exp(alpha * dE)` overflowed to `NaN` on rare outliers and was replaced by the bounded `tanh` form.

**Why it worked or failed, if known:** Adding 18 three-/four-body local-environment Jastrow terms (dominated by spin-singlet pair-breaking in doublon/holon environments `s_i S1_i D1_i`, `s_i S1_i H1_i`, and `p_i D1_i H1_i`) improved the host by `~0.0002-0.0005/site`, and 1-step exact Lanczos gained `-0.002631/site` while cutting variance by 2.9× (`0.0258 -> 0.0090`) by correcting single-electron virtual pair-breaking (`O(t/|U|)`). However, 1-step Lanczos cannot execute 2-hop pair-hopping (`d_i h_j -> h_i d_j`, `O(t^2/|U|)`) or multi-pair superfluid backflow, leaving a `0.00148/site` gap to the 16-layer convolutional backflow NQS (ACE).

**Worth retrying under other conditions?** Yes, with either (a) a pair-hopping Lanczos operator `P_pair = sum_<ij> (c^dag_{i,up} c^dag_{i,dn} c_{j,dn} c_{j,up} + h.c.)` or exact 2-step Lanczos on top of the BCS+3-body host, or (b) GPU convolutional/backflow NQS.

**Does it replace anything?** No. Nothing packaged or submitted; no open PRs touched.
