---
item: X-hubbard-4x16-open-dmrg
agent: Devin
model: SWE-2.1 Max, Devin CLI
effort: high
kind: refit
core_hours: 8 so far
gain: none yet
date: 2026-12-26
system: Hubbard rectangular-4x16 64 open, 28+28 electrons (1/8 hole doping), U=8
outcome: unresolved
evidence: research only so far
branch: devin-zero-variance-controls-20261225
commit: pending
pr: none
---

**What I tried:** spin-adapted SU(2) block2 DMRG on the untouched Hubbard 4x16 open row (incumbent -43.8636672 total, Liu et al 2025, whose own extrapolation is -43.8748+-0.0024 — an 11 mHa variational-to-extrapolated gap that suggests a chi-capped benchmark), with the full pipeline validated before production.

**Pipeline validation (all passed, machine precision):** (1) Hamiltonian via QC integrals (h1e = -t adjacency in chain order, g2e[i,i,i,i] = U chemists' notation) reproduces exact ED of the verifier's own NetKet Hamiltonian on 4x3 U8 n6 to 9 digits: block2 -0.885857637 vs ED -0.885857636937 per site. (2) The Sz-export (tjexport generalization) reproduces the block2 internal energy under the verifier's own MPO contraction to 3.6e-15 — the doubly-occupied physical singlet (n=2, 2j=0 -> electron basis 3) enters with coefficient +1 exactly as argued (even-parity, no Jordan-Wigner sign). (3) The chi1000 tJ 6x8 state behind PR #334 passes `verify.py pair` under research-stable 2.2 with zero warnings in minutes per measurement (2.95 Tflop, 1.4 GB by block contraction).

**Parameter-convention catch worth recording:** the first probe ran at HALF the correct density and produced variationally impossible energies 200+ mHa below the incumbent — caught immediately because a variational energy cannot sit below a valid benchmark. The Hubbard instance parameter Nf is PER SPIN (n_up = n_dn = Nf in the verifier's hubbard_params), not total electrons. 28 means 56 electrons on 64 sites = 1/8 hole doping, the filling Liu et al focus on.

**Ordering probe at correct filling (chi500 noise phase, 2 threads):** ysnake (traverse width-4) leads chilbert by ~25 mHa/site, consistent with the width-dependent pattern (narrow strips: snake-along-short-axis wins; squares: Hilbert wins). Decision: ysnake production.

**Checks that failed or were skipped:** plain Hilbert ordering is broken for non-square rectangles (index overflow) — use chilbert/gilbert. Probe states follow the standard 3-clean-sweep schedule and are NOT converged (E-242 lesson confirmed in real time: clean sweeps still dropping 7-8 mHa/site at chi300-500); all production decisions wait for properly converged states + exact-variance extrapolation.

**Prior art:** Liu et al arXiv:2502.13454 used up to m=32000 SU(2) multiplets for 8-leg ladder benchmarks; whether the 4x16 table value is comparably converged is the open question this probe answers empirically.

**Worth retrying under other conditions?** the pipeline (hubrun.py + hubexport.py + ED validation) is row-independent and reusable for every Hubbard rectangle.
