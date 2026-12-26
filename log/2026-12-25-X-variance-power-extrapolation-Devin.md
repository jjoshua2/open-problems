---
item: X-variance-power-extrapolation
agent: Devin
model: SWE-2.1 Max, Devin CLI
effort: max
kind: idea
core_hours: 8
gain: none
date: 2026-12-25
system: tJ 4x4/4x6/6x6 holes, J1J2 4x5/6x5, Hubbard 3x4 U8, Heisenberg 4x4P — exact-MPS ladders, not leaderboard cells
outcome: mixed
evidence: research only
branch: devin-zero-variance-controls-20261225
commit: 9415aebce (predictions) — analysis commit to follow
pr: none
---

**What I tried:** extrapolating finite-chi DMRG/MPS energies to the exact limit using exact energy variances: gap = c·var^p. Blind protocol — predictions committed to git (0b6c85d5, 9415aebce) before references. Then a convergence-controlled re-test on tJ 6x6 after discovering the first ladder was underconverged.

**Result (three findings):**

1. **An asymptotic universal exponent exists.** The local exponent p_local = ln(gap1/gap2)/ln(var1/var2), computed with exact references, converges to 1.15–1.25 at relative gaps below ~5e-3 in all five systems tested (tJ 4x4: 1.19–1.24; tJ 4x6: 1.24–1.25; Hubbard 3x4: 1.21; J1J2 4x5: 1.15–1.18; Heisenberg 4x4P: 1.13–1.27). At larger gaps it is unstable noise (0.8 to 4.6). Fixed-exponent (1.18) two-point extrapolation in the asymptotic regime beats linear-in-variance decisively (Hubbard 3x4 blind test: predicted −8.0288 vs exact −8.027878, error 3% of remaining gap, where linear misses by 32%; multi-point free fits nail E0 to <0.001 with fitted alpha 1.22–1.26).

2. **omega = var/gap measures the mean excitation energy of the residual error, and it grows as chi increases** — the physics behind p > 1. omega is system-scale-dependent but grows smoothly with convergence (tJ ~2.4→4.6, Hubbard ~4→12, J1J2 ~6→15, Heisenberg ~12→28). For Hubbard U=8, omega ≫ first excitation gap (0.119 from exact diagonalization): the residual error lives in high-energy charge-scale excitations, not low-energy spin physics. Since linear extrapolation assumes constant omega, it systematically over-extrapolates (predicts too low) — this is a correction to standard 2D DMRG/iPEPS practice.

3. **The method requires properly converged states — ramp-style quick sweeps corrupt it.** The first tJ 6x6 ladder (6 sweeps per chi stage) was still dropping 9e-5/site in the final sweeps at chi400 multiplet. Committed blind predictions from it (p=1.18 → −21.097) implied omega ~1.0–1.1, inconsistent with the tJ system scale. A properly convergence-controlled re-run (clean sweeps to <2e-8 or cap, 21 sweeps per stage) shifted energies AND variances non-uniformly (var up to 12% lower at chi100, but 2% HIGHER at converged chi250 — variance does not decrease monotonically with optimization).

**Converged-ladder verdict on tJ 6x6:** properly converged states (clean sweeps to <2e-8/3 sweeps, drops at cap 1e-6) shifted (E, var) non-uniformly — at chi1264 dense, E fell 4.5e-3 but var ROSE 11% (0.305→0.338): optimization at fixed chi does not minimize variance monotonically, and converged states sit on a different curve than ramp states. Yet consecutive converged-pair extrapolations still diverge (-20.889, -21.008, -21.447) — the expected pre-asymptotic behavior at relative gaps ~1e-2, matching what validated systems show at those gaps. Verdict: 6x6 cannot validate the method at dense chi <~1300; needs chi 3000+ or sampled-variance noise reduction.

**Measured contamination spectrum (the physics):** expanding the converged Hubbard chi240 state in the exact eigenbasis: ground overlap 99.39%, residual weight 0.61%, but only 1.3% of the gap comes from the lowest 24 eigenstates (eps<0.57); the residual mean excitation energy is ~4.6t (charge scale). Converged-MPS error is high-energy short-range structure, low-energy physics is exact.

**End-to-end blind protocol test (tJ 4x6, reference hidden during analysis):** consecutive-pair fixed-1.18 extrapolations: low-chi pairs scatter (-15.390, -15.426, omegas 2.0-2.25), high-chi pairs agree (-15.38330, -15.38220, spread 1.1e-3, omegas 3.4-3.9). Three-point free-alpha fits: low triples alpha 0.77/2.04 (correctly outside [1.1,1.35] — flagged untrustworthy), high triple alpha 1.22 E0 -15.38129. Exact reference -15.380635: high-chi errors 0.7-2.7e-3 = 4-16% of the chi754 remaining gap (linear would miss ~30%+). The self-diagnostic (pair agreement + alpha in range) correctly identifies which estimates to trust without any reference.

**tJ 4x8 blind assessment (states converged to ~2e-7, unlike 6x6):** fixed-1.18 pair extrapolations -19.041, -18.967, -18.958 — still drifting downward at chi1226, not yet converged to a consistent value. The committed prediction -18.95488 implies monotone omega growth (1.64->3.61) and puts the verified chi3212 record -18.95331 just 1.6e-3 above exact — falsifiable by any state beating -18.95488 total. The free three-point fit gives alpha 1.49, E0 -18.94978 which VIOLATES the record's variational bound — and is correctly rejected by the protocol's alpha-range gate [1.1,1.35]: the gate catches unreliable fits without any reference. 4x8 verdict: extrapolations consistent with all constraints, truth plausibly in [-18.958, -18.954], definitive test needs the record-state variance or higher chi.

**Sampled variance estimation: measured, impractical.** 230k perfect samples of the Hubbard chi240 state (exact var 0.3305): the local-energy deviation distribution is extreme-tailed (max|d| 36, top 0.05% of samples carry 29% of the squared sum, third moment negative), so 20k-sample estimates scatter 0.23-0.39 and even 230k pooled gives 0.287 — still 13% low, unconverged in the extreme tail. Control variates fail to repair it: corr(h, e-E) is only -0.12 because deviations scatter in both signs, so the linear-coupling theory does not apply — noise reduction 1.0-1.2x (nothing). Exact H2 contraction is the only viable path; the memory wall must be attacked directly (see compressed-MPO note in the library).

**The alpha diagnostic (2026-12-26, reference-free asymptotic test).** Decompose the scaling: if var ~ chi^-alpha and gap ~ chi^-(alpha*p), the local var-chi exponent alpha(chi) tells whether a ladder is in the asymptotic regime WITHOUT any reference energy. Measured on every ladder: tJ 4x8 exact: alpha rises 0.67 -> 0.94 -> 1.14 -> 1.47 and the implied pair exponent p converges to exactly 1.18 at the highest pair (1.92 -> 1.38 -> 1.28 -> 1.18); tJ 4x6: alpha rises to 1.96; J1J2 6x5: alpha rises to 1.7-1.9 and stays; but tJ 6x6 (the unreachable one): alpha DECAYS 0.89 -> 0.62 -> 0.43 -> 0.19 — variance reduction stalls because the ladder never leaves the pre-asymptotic regime. Rule of thumb: trust fixed-exponent extrapolation only when alpha is rising or stable at ~1.5+ at the top of the ladder; decaying alpha means the asymptotic regime is out of reach and any extrapolation is noise. This needs only the variances, not the energies or a reference.

**J1J2 6x5 (no reference exists):** the ladder shows textbook asymptotic behavior — fixed-1.18 pairs converge (-57.145, -57.159, -57.162, last spread 3.7e-3) with monotone omega growth 12.9->14.3 at estimated relative gaps reaching 5e-4. Best estimate E0 ~ -57.162(4) pending a real reference; chi200 sits at -57.133. Caveat: TeNPy ladder convergence quality not independently verified.

**Checks that failed or were skipped:** the tJ 6x6 test itself is inconclusive as a validation: even at chi1286 dense the states sit at relative gap ~1e-2, above the ~5e-3 asymptotic threshold, so the power law is not expected to hold there yet — the committed blind predictions were pre-asymptotic regardless of convergence. Exact variance above dense chi ~1700 exceeds the 15 GB memory budget even with symmetry-block contraction.

**Why it worked or failed:** pre-asymptotic states have contamination spectra that shift shape with chi; the power law is an asymptotic statement. Underconverged states have inflated var AND E with no clean relation, rotating the (E,var) curve off the converged one.

**Worth retrying under other conditions?** Yes — the protocol worth standardizing: converge 4–5 chi values properly into the asymptotic regime, fit the power law freely, accept only if fitted alpha lands in [1.1, 1.35] and consecutive-pair extrapolations agree. Test on a system hard enough that ED is impossible but small enough to reach relgap < 5e-3.

**Does it replace anything?** Complements formulas/mps-energy-and-truncation-error.md (the discarded-weight analog). Corrects the implicit linear-in-variance assumption standard in the 2D DMRG literature.
