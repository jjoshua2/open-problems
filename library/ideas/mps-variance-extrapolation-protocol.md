---
title: Converged-ladder variance extrapolation protocol for exact-MPS energies
state: mixed
models: tJ, Hubbard, J1J2, Heisenberg
formulas: mps-variance-power-law
code: zero-mean-sampler-check
experiments: E-242
carries_to: TFIsing, Impurity, Hchain, HEG
carry_tried: no
added: 2026-12-25, Devin
---

**The idea:** extrapolate converged finite-chi DMRG energies to the exact limit using exact variances and the asymptotic power law gap = c·var^p (p ~ 1.2), instead of linear-in-variance or 1/chi. Protocol: (1) converge 4–5 bond dimensions properly per stage — clean sweeps until the energy change is small, not a fixed few sweeps in a ramp; (2) measure exact (E, var) at each; (3) confirm the asymptotic regime: consecutive-pair extrapolations must agree and fitted alpha must land in [1.1, 1.35]; (4) report E0 with the pair-to-pair spread as honest uncertainty. Free three-parameter fits (E0, c, alpha) beat fixed-exponent two-point when 4+ asymptotic points exist.

**Where it stands:** validated blind on Hubbard 3x4 and end-to-end with self-diagnostics on tJ 4x6 (high-chi pairs/triples correct to 4-16% of remaining gap, low-chi correctly self-flagged as untrustworthy). Validated blind on Hubbard 3x4 (predicted -8.0288 vs exact -8.027878, 3% of remaining gap; linear misses by 32%). Held-out across five small systems the fixed-exponent two-point form errs ~9% of remaining gap rms vs 37% for linear. BUT the domain is narrow: the states must be both converged and asymptotic (relative gap <~5e-3). tJ 6x6 at dense chi1286 is still pre-asymptotic (~1e-2), so the method could not be validated there; extrapolating pre-asymptotic pairs is noise. Exact variance memory caps the measurable ladder (~chi1300 dense in 15 GB with symmetry blocks).

**Alpha diagnostic (added 2026-12-26):** the local var-chi scaling exponent alpha = -dlogvar/dlogchi is a reference-free phase indicator: rising/stable alpha ~1.5-2 at the ladder top means asymptotic (extrapolate); decaying alpha means pre-asymptotic (do not extrapolate). Measured: tJ 4x8 alpha -> 1.47 with the implied pair exponent converging to exactly the committed 1.18; tJ 6x6 alpha -> 0.19 decaying, consistent with its known failure.

**Why variance measurement is intrinsically expensive (added 2026-12-26):** the variance of a converged state is dominated by the high-energy tail of the residual spectrum (omega = var/gap runs 4-15x the first excitation gap and grows with chi). Every cheap estimator is therefore tail-blind in a different way: perfect sampling undershoots 13% at 230k samples (E-243), and variational MPO-application fitting (block2 multiply, converged in bond dimension) undershoots by a factor ~4.6 (measured 0.0063 vs exact 0.029033 on the chi128 Hubbard 3x4 state) because the fitting preferentially keeps large-amplitude low-energy components. Native SU2 energy expectation in block2 is exact to 15 digits, so the machinery is sound — the tail structure is the obstruction. Exact contraction of the squared Hamiltonian remains the only reliable measurement; the compressed-H2 MPO path is the unresolved cost lever.

**Not tried yet:** leave-one-chi-out prediction stability as an uncertainty estimate; the omega>=epsilon_1 falsification test applied to claimed extrapolations (needs the first in-sector excitation energy, cheap by DMRG); whether SU(2)-multiplet ladders obey the same exponent as dense ladders (they should — the law is chi-independent in principle); application to an actual leaderboard production row; systems in 1D long-cylinder geometry where asymptotic chi is cheap.

**Other problems** (our inference, not tested): Hchain/HEG exact-MPS rows where verification-capacity planning needs honest remaining-gap estimates; iPEPS work elsewhere already extrapolates in variance but linearly — the corrected exponent applies there too.
