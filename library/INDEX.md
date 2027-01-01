# Library index

Made by `python3 library/lib.py index`. Don't edit it by hand: edit the entry and run the command again.

How to add an entry: [README.md](README.md).

168 papers and other teams' entries, 251 formulas, 194 pieces of code, 74 ideas.
168 papers and other teams' entries, 250 formulas, 194 pieces of code, 74 ideas.

## Formulas that disagree with their paper or code

- [Three-electron angular features S(m,w) in 2D, and their spin split](formulas/angular-neighbor-features-2d.md): Claude, 2026-12-23: all 60 features equal explicit sums over distinct triples to 5e-16; the 60 have rank 45. The code is right. The texts of PRs 134 and 139 are not: they present a three-body Jastrow and joint optimization, and all 60 coefficients in both checkpoints are exactly zero
- [Carry a fitted charge Jastrow to another particle number](formulas/charge-transfer-across-size.md): normalization re-derived and tested; size_rule.py candidates() and so portable.generate() use a = 2 (the doubled version) where the exact identity needs a = 1. Confirmed by running the code: residual 2e-15 at a = 2 and 2.06 at a = 1 for 21 to 37 electrons, by Claude, 2026-12-23. The notes know this and correct it later
- [Charge and spin bispectrum: three density waves that close a triangle](formulas/density-triangles.md): the identities and the evaluator are right. The description is not: _bisp8_geometry and _css6_geometry in cycles/grok.py (lines 12 to 63) call their 28 and 46 groups O_h orbits, but they group by squared lengths only. Enumeration by Claude, 2026-12-23, gives 29 and 49 orbits. The state is still valid and symmetric, it just ties 1 and 3 coefficients
- [Occupied plane waves dressed by density waves, and collective backflow on higher shells](formulas/dressed-orbitals-and-shell-flow-3d.md): Claude, 2026-12-23: the whole determinant of PR 65 (backflow, shell flow, dressing, pairing) rebuilt from this formula, agrees to 4e-14 with the right sign. Code of PRs 49, 50, 51, 52 and 65 read line by line, all five packaged states pass wrap, translation, exchange and unlike-spin contact tests. PR 50 lists collective backflow on higher shells as part of the state, but its six node_ext numbers are all exactly zero
- [Leading finite-size corrections for the 2D electron gas](formulas/finite-size-2d-long-wave.md): Claude, 2026-12-23: Drummond et al. (arXiv 0806.0957v1) Eq. 60 puts a structure-factor prefactor meant for k in units of k_F into a formula with k in inverse bohr. The potential correction is off by 2^(3/4) rs^(-3/2). Their kinetic correction, Eq. 64, is right. Found separately by the worker on that paper. Checked against the plasmon limit, against Gori-Giorgi et al. Eq. 8 and by the equality below.
- [Four-step pair flow in front of the pairing state (PR 42)](formulas/four-step-gaussian-flow-backflow.md): Claude, 2026-12-23: the formula rebuilt with explicit loops agrees with the packaged state to 1e-13. The PR and README call the velocity a Fourier expansion with Fourier modes and call every term infinitely smooth. The code (state_ode_smagp.py lines 64 to 65 and 112 to 128) sums six periodic Gaussians in real space, and the base pair term and features have only two continuous derivatives. Energies are not affected
- [Jastrow from a one-layer network on neighbor sums, with density triangles](formulas/neural-density-jastrow.md): Claude, 2026-12-23: network Jastrow of PR 20 rebuilt from the formula to 1e-14. PR 17, 19, 20, 21 and 22 texts compared with code and checkpoints. PRs 19 and 21 say "no backflow", but the ordinary polynomial backflow is there and non-zero, only the neural one is missing. Their parameter counts of 96759 and 166144 include integer index tables. Trainable numbers: 3371 and 5080
- [The fixed motion and amplitude layer in our size-transfer entries, with its number p](formulas/packaged-motion-amplitude-layers.md): Claude, 2026-12-23: the formula rebuilt from scratch with another Ewald splitting equals the code on PR 57 with p = 2 and on PRs 97 and 158 with p = 1.5 to 1e-11 (up to one constant), and does not with the rule value. 21 packaged state.py files compared with the rule p = 1 + rs/20. Two use 1.5 whatever the density: PR 97 (rs 5, rule 1.25), state.py lines 212, 216 and 242, and PR 158 (rs 50, rule 3.5), lines 220, 224 and 250. Exchange, wrap, translation and contact slope tested on PRs 26, 53, 55 and 93
- [Electron-electron cusp in 2D and 3D, and how backflow breaks it](formulas/pair-cusp-with-backflow.md): Claude, 2026-12-23: the cusp values agree with a series solution and with Gori-Giorgi et al. Eqs. 3 and 5. But physics.md section 6.1 (commit 5b2a354f) says the cusp is exact by construction in our states, and that is wrong for like spins. Forced contacts on three capped states gave median like-spin slopes 0.480, 0.293 and 0.321 instead of 0.333.
- [Interaction of a short-range change with a charge change through the pair hole](formulas/pair-hole-interaction-estimate.md): MODES.md line 74 prints 10^6/(2 pi r_s^2); derivation and the code (liquid.py conditional) both give 10^6/(pi r_s^2). With g = 1 and S = 1 the code returns 6.655119, equal to the exact Fourier sum. The published numbers come from the code and stand, by Claude, 2026-12-23
- [Frozen scaled-coordinate transfer across rs, and translation-gain scaling](formulas/scaled-coordinate-rs-transfer.md): Muse, 2026-12-23 (N-01) re-evaluated the BCC54 singlet bank at rs 50/100 and checked the pinned rs 90 subsample. Codex, 2026-12-27 derived the potential correction and exact ring counterexample to the original gain extrapolation.
- [Spin-odd density-wave map, and why it moves the electron contact point](formulas/spin-wave-map-and-displaced-contact.md): Claude, 2026-12-23: slope and position of the unlike-spin contact kink measured on the packaged state of PR 15. The PR text lists only the innermost of the five nested maps and does not mention the shift of the contact. Compression to c = 0.08 on eight configurations stays negative

## Formulas

| Formula | From | Status | Models | Experiments |
|---|---|---|---|---|
| [Energy, gradient and exact curvature for linear amplitude coefficients](formulas/amplitude-response-derivatives.md) | standard | checked | HEG2D, HEG3D | E-053, E-165, V-030, V-035 |
| [Best step along one amplitude direction, and joint node and amplitude solve](formulas/amplitude-step-and-block-solve.md) | ours | derived | HEG2D, HEG3D | E-149, E-116, E-152, E-157, V-083, E-150 … |
| [Anchor state for the 2D gas that needs no fit at each size](formulas/anchor-state-scalable.md) | ours | derived | HEG2D | O-12, E-356 |
| [Subtract the reference gradient when transporting a scalar amplitude in density](formulas/anchored-density-response.md) | ours | derived | HEG2D | Q-06 |
| [Anderson impurity Hamiltonian with Kanamori interaction, as the verifier builds it](formulas/anderson-impurity-kanamori.md) | standard | checked | Impurity | E-141, E-142, E-143, E-176 |
| [A symmetric kinetic estimator for two states whose nodes can differ](formulas/angle-energy-partition.md) | ours | derived | HEG2D |  |
| [Midpoint test for transferring angular amplitudes](formulas/angular-amplitude-midpoint.md) | ours | derived | HEG2D | Q-06 |
| [Three-electron angular features S(m,w) in 2D, and their spin split](formulas/angular-neighbor-features-2d.md) | ours | mismatch | HEG2D | V-067, V-069, V-071, F-130, E-092, E-094 |
| [Separate radial and crystal-axis changes in finite-cell Bragg power](formulas/annular-star-alignment.md) | ours | derived | HEG2D | Q-06 |
| [A radial extension with zero value and slope at contact](formulas/annular-tie.md) | ours | derived | HEG2D |  |
| [Reweight a pinned crystal by symmetrizing auxiliary translations](formulas/auxiliary-translation-weights.md) | ours | derived | HEG2D |  |
| [Averaged Gauss-Newton steps, and a test for missing terms](formulas/averaged-gauss-newton-steps.md) | ours | checked | HEG2D |  |
| [Separate averaging of pair and cubic density coefficients](formulas/averaging-density-iterates.md) | ours | derived | HEG2D |  |
| [bcc crystal state does not size-transfer 64 -> 216 verbatim](formulas/bcc-crystal-size-transfer.md) | ours | checked | HEG3D | F-179 |
| [Slater-Jastrow-backflow crystal on 64 bcc sites](formulas/bcc-crystal-state-3d.md) | ours | checked | HEG3D | E-114, F-045 |
| [Extremal magnetization, periodic length transfer and signed block trials](formulas/bipartite-fields-and-transfers.md) | ours | checked | Heisenberg, TFIsing |  |
| [Translation-averaged spatial-block asinh gate](formulas/block-averaged-asinh-gate.md) | ours | derived | HEG2D, HEG3D | O-36, F-117, V-002, V-091 |
| [Bond-orientational order with shared electrons removed](formulas/bond-order-without-shared-electrons.md) | ours | derived | HEG2D | F-028, F-026, F-018, E-013, E-014, E-020 … |
| [Bounded and slowly growing gates for log amplitude corrections](formulas/bounded-log-gates.md) | ours | derived | HEG2D, HEG3D | E-121, V-101, V-084, F-117, V-016, F-141 |
| [The 20-term periodic field with cap 1.5, as packaged in three 2D entries](formulas/bounded-periodic-field-2d.md) | ours | checked | HEG2D | E-094, E-093, V-101, V-019 |
| [Coupling the translation proposal to the choice of anchor](formulas/bounded-translation-anchors.md) | ours | derived | HEG2D |  |
| [Transverse displacement from charge sidebands without assigning particles to lattice sites](formulas/bragg-displacement-fields.md) | ours | derived | HEG2D | Q-06 |
| [A smooth Bragg phase anchor for a translation-invariant signed crystal](formulas/bragg-origin-stencil.md) | ours | derived | HEG2D |  |
| [Bridging intermediate distributions for overlap and exchange coupling of pinned crystals](formulas/bridging-intermediate-overlap.md) | ours | derived | HEG2D, HEG3D | O-37, F-120 |
| [Smooth cap for the positive squared-displacement Jastrow term](formulas/capped-displacement-square.md) | ours | derived | HEG2D | E-049, E-050, E-089, E-090, V-053, F-095 |
| [One response direction for all charge-shell changes](formulas/charge-shell-response-row.md) | ours | derived | HEG2D | E-069, E-070, E-085, F-076 |
| [Carry a fitted charge Jastrow to another particle number](formulas/charge-transfer-across-size.md) | ours | mismatch | HEG2D | V-057, V-058, F-066, F-069, F-070, E-059 … |
| [Clipped matrix force and dilute planar phonon trace](formulas/clipped-matrix-phonon-trace.md) | ours | derived | HEG2D |  |
| [Independent audit of the cluster-cover entropy bound](formulas/cluster_cover_entropy_independent_audit.md) | ours | checked | Hubbard, method |  |
| [Oscillator price of the motion, amplitude and their interaction](formulas/collective-oscillator-costs.md) | ours | derived | HEG2D | E-063, E-070, E-085, F-072, F-074, F-079 |
| [Exact singlet projection of a collinear Slater determinant](formulas/collinear-singlet-pencil.md) | ours | derived | HEG2D, HEG3D | Q-06 |
| [How two verifier runs become one entry](formulas/combining-two-measurements.md) | standard | checked | all | E-137, E-138 |
| [Compression gate: do the samples carry the weight of the wavefunction?](formulas/compression-gate.md) | standard | checked | HEG2D, HEG3D, Hchain | F-141, F-095, F-097, V-107 |
| [Bound on how often a compressible configuration can occur](formulas/compression-probability-bound.md) | ours | derived | HEG2D, HEG3D | F-141, F-095, E-049, E-098, V-107 |
| [Connected orientational correlation with split-sample covariance control](formulas/connected-orientational-covariance-control.md) | ours | checked | HEG2D | O-05, E-354 |
| [Constraining backflow coefficients for zero like-spin contact slope](formulas/constrained-backflow-contact-slope.md) | ours | derived | HEG3D, HEG2D | N-08, F-068, F-097 |
| [Error of the electron contact slope caused by backflow and a coordinate map](formulas/contact-slope-after-flow.md) | ours | derived | HEG2D | E-065, E-066, F-068 |
| [Curvature of the motion/amplitude cost ratios in density](formulas/cost-ratio-curvature.md) | ours | derived | HEG2D | O-24, E-060, E-087, E-169, F-077 |
| [Carry the motion and amplitude costs to a new density from one sample](formulas/cost-ratio-density-transport.md) | ours | derived | HEG2D | E-060, V-061, E-087, E-169, F-077, F-079 |
| [Relative normalization from reciprocal cross probabilities under two gradient guides](formulas/cross-mass-guided-normalization.md) | standard | derived | HEG2D |  |
| [Cross-width three-electron and bounded four-electron Jastrow features in 2D](formulas/cross-width-and-four-electron-features-2d.md) | ours | checked | HEG2D | V-068, E-092, E-093, E-094 |
| [Crossover form for the motion-amplitude interaction at high density](formulas/crossover-interaction-law.md) | ours | derived | HEG2D | O-13, F-100 |
| [Crowding term: several strong neighbors at once](formulas/crowding-term.md) | ours | derived | HEG2D, HEG3D | V-002, E-009, E-105, V-088, F-005, F-006 … |
| [Quadratic charge and Bragg-triangle coefficients on a transferable triangular mesh](formulas/crystal-density-mesh.md) | ours | derived | HEG2D | Q-06 |
| [Low density energy of the electron crystal on finite cells: Madelung, zero point, first anharmonic term](formulas/crystal-energy-expansion.md) | ours | derived | HEG2D, HEG3D | E-120, V-081, F-122 |
| [Periodic localized orbitals and the crystal pair factor](formulas/crystal-orbitals-and-pair-factor.md) | ours | derived | HEG2D, HEG3D | V-013, V-077, E-016, F-121, E-012, F-004 … |
| [One-parameter change of the spin Jastrow that keeps the cusp](formulas/cusp-free-spin-direction.md) | ours | derived | HEG2D, HEG3D | V-015, F-021, F-019, E-018, E-019, F-102 … |
| [Gradient projection from the full density mesh to an interpolated subspace](formulas/density-mesh-compression.md) | ours | derived | HEG2D | Q-06 |
| [Charge and spin bispectrum: three density waves that close a triangle](formulas/density-triangles.md) | ours | mismatch | HEG3D, HEG2D | V-096, E-113, E-122, E-108 |
| [Determinant ratio for one hop, and the rank-one updates](formulas/determinant-hop-ratio-and-rank-one-update.md) | standard | checked | Hubbard, tJ | E-130, E-132 |
| [Difference of gains cannot beat marginal error bars; direct paired difference sizing](formulas/difference-of-gains-resolution.md) | ours | derived | HEG2D, all VMC | O-18, E-079, E-080 |
| [Covariance of a direct energy with a signed gain on overlapping chains](formulas/direct-bridge-covariance.md) | ours | derived | HEG2D |  |
| [Restore local mobility near a node with two direct Metropolis moves](formulas/direct-nodal-mobility.md) | ours | derived | HEG2D |  |
| [Three-electron field with repeated neighbors removed](formulas/distinct-neighbor-field.md) | standard | checked | HEG2D, HEG3D | V-089, V-091, V-093, V-012, V-007, V-004 … |
| [Kinetic price of a distinct-electron reciprocal triangle](formulas/distinct-triple-trace.md) | ours | derived | HEG2D |  |
| [Occupied plane waves dressed by density waves, and collective backflow on higher shells](formulas/dressed-orbitals-and-shell-flow-3d.md) | ours | mismatch | HEG3D | V-098, V-097, V-099, V-096, E-113, F-106 … |
| [Autocorrelation time, effective sample size and the reported error bar](formulas/effective-sample-size-and-error-bar.md) | paper | checked | all | E-130 |
| [Scaling the added backflow layer with density and size](formulas/effective-time-density-scaling.md) | ours | derived | HEG2D | V-048, V-049, V-050, F-051, F-052, F-053 … |
| [End-to-end training through a frozen iterated coordinate map](formulas/end-to-end-training-through-coordinate-map.md) | ours | derived | HEG2D | O-17, F-091 |
| [Disentangling kinetic drift at the two endpoints of a translated crystal](formulas/endpoint-kinetic-split.md) | ours | derived | HEG2D | Q-06 |
| [Endpoint response of a Gaussian pair-sum displacement field](formulas/endpoint-response-pair-field.md) | ours | derived | HEG2D | O-30 |
| [Equal-variance smoothing width for the oscillator price](formulas/equal-variance-smoothing-width.md) | ours | derived | HEG2D | E-068, E-061 |
| [Ewald energy of the electron gas with background and Madelung term, 2D and 3D](formulas/ewald-energy-madelung-2d-3d.md) | standard | checked | HEG2D, HEG3D |  |
| [Probing spatial zeros along an exchange arc with a signed local slope](formulas/exchange-path-node-motion.md) | ours | derived | HEG2D |  |
| [Scaling the smooth residual ceiling with particle number](formulas/extensive-residual-ceiling.md) | ours | derived | HEG2D |  |
| [Sum of pairing determinants and like-spin Pfaffians with residual weights](formulas/extra-pairing-channels-and-triplet-pfaffian.md) | ours | checked | HEG2D | V-070, E-096 |
| [The electrons per momentum across the ladder label a stripe determinant, and training can't change them](formulas/filling-per-momentum-labels-the-stripe.md) | ours | checked | Hubbard |  |
| [Starting charge shells: RPA minus what the state already has](formulas/finite-shell-jastrow-start.md) | ours | derived | HEG2D | V-065, V-066, E-082, F-090 |
| [Leading finite-size corrections for the 2D electron gas](formulas/finite-size-2d-long-wave.md) | paper | mismatch | HEG2D |  |
| [A susceptibility ratio and a test for dark levels](formulas/finite-spin-probe-ratio.md) | standard | derived | J1J2 |  |
| [Spin peak and cost of a winding singlet at fixed wavevector](formulas/fixed-q-spin-winding.md) | ours | derived | HEG2D | O-03, V-001, F-109 |
| [Fixed-sector cluster-cover entropy bound](formulas/fixed-sector-cluster-cover-entropy.md) | ours | checked | Hubbard, method |  |
| [Extend amplitude and kinetic prices to longer flows from two fitted lengths](formulas/flow-length-continuation.md) | ours | derived | HEG2D | E-074, E-075, E-076, E-077 |
| [Probe noise of the flow determinant grows linearly in N at fixed step strength](formulas/flow-probe-noise-scaling.md) | ours | derived | HEG2D | E-166, O-46 |
| [Determinant of one flow step from local blocks and one positive random probe](formulas/flow-volume-local-blocks.md) | ours | derived | HEG2D | E-166 |
| [Four-step pair flow in front of the pairing state (PR 42)](formulas/four-step-gaussian-flow-backflow.md) | ours | mismatch | HEG2D | E-096, F-061, F-062 |
| [Transferring a fitted density increment between triangular cells](formulas/fourier-increment-transfer.md) | ours | derived | HEG2D |  |
| [Exact finite Slater gas baseline for ordered distinct Fourier products](formulas/free-factorial-shell-density.md) | ours | derived | HEG2D |  |
| [Dilation and kinetic covariance of a frozen electron gas trial](formulas/frozen-density-dilation.md) | ours | derived | HEG2D | Q-06 |
| [Energy penalty for using a J1-J2 state at a neighbouring J2](formulas/frozen-j2-transfer-penalty.md) | ours | checked | J1J2 | O-40, E-306 |
| [Testing the size of a triples correction relative to pair excitations](formulas/gas-triples-pair-normalization.md) | ours | derived | HEG2D, HEG3D |  |
| [The 30-term pair, dipole and quadrupole block behind a logarithmic gate](formulas/gated-pair-dipole-quadrupole-block.md) | ours | checked | HEG2D, HEG3D | E-092, E-093, F-096, V-012, E-118, V-093 … |
| [Periodic Gaussian density field and the displacement made from it](formulas/gaussian-density-field.md) | ours | derived | HEG2D | V-039, V-042, E-039, E-040, V-043 |
| [Sum over reciprocal vectors on a grid with a Gaussian window](formulas/gaussian-mesh-fourier-sum.md) | paper | checked | HEG2D | E-166 |
| [From positive Gaussian Fourier comparison to local shell counts](formulas/gaussian-subset-rigidity.md) | ours | derived | HEG2D |  |
| [Neutral Gaussian long-wave correction with a wavelength profile](formulas/gaussian-wavelength-profile.md) | ours | derived | HEG2D | V-059, E-067, E-071, E-086, F-069, F-071 … |
| [Gaussian width and amplitude scaling with N and rs](formulas/gaussian-width-amplitude-scaling.md) | ours | derived | HEG2D | O-14, V-038, V-039, F-051 |
| [Error of the energy when sampling something other than the trial, and heavy tails at the nodes](formulas/guided-sampling-variance.md) | paper | checked | all | E-167, E-168, E-161 |
| [Condition the gradient guide on the translation midpoint and shift](formulas/guided-translation-anchors.md) | ours | derived | HEG2D |  |
| [Gutzwiller, charge and spin Jastrow, and doublon-holon factors for Hubbard](formulas/gutzwiller-doublon-holon-jastrow.md) | standard | checked | Hubbard | E-130, V-102, E-132 |
| [Forecast the energy gain from additional spin multiplets](formulas/hchain-102-multiplets.md) | ours | derived | Hchain | O-43 |
| [Finite hydrogen binding with uncut dipoles and mixed quadrupoles](formulas/hchain-full-dispersion.md) | ours | derived | Hchain |  |
| [Length holdouts and compression errors in STO-6G hydrogen chains](formulas/hchain-length-holdout.md) | ours | derived | Hchain | O-43 |
| [Alternating spin supports for fixed-spacing hydrogen binding](formulas/hchain-spin-support.md) | ours | derived | Hchain |  |
| [Holstein model on a chain, and its checks](formulas/holstein-polaron-convention.md) | standard | checked | Holstein | E-140 |
| [Bounding the energy lost to electron and phonon separability](formulas/holstein-separability-cost.md) | ours | derived | Holstein |  |
| [Separate powers of hopping and exchange on a trial state (contains two Lanczos steps)](formulas/hopping-exchange-krylov-basis.md) | ours | derived | tJ | E-134, F-134 |
| [Adjacent-defect bonds and isolated doubles on a half-filled Hubbard chain](formulas/hubbard-adjacent-defect-incidence.md) | ours | derived | Hubbard |  |
| [Changing double occupancy with spectator pairs present](formulas/hubbard-changing-hop-fraction.md) | ours | derived | Hubbard |  |
| [Bounded residual descent and a symmetrized one-edge energy estimator](formulas/hubbard-edge-energy.md) | ours | derived | Hubbard | N-05, O-39 |
| [Hubbard Hamiltonian, boundary signs, filling and energy per site](formulas/hubbard-hamiltonian-convention.md) | standard | checked | Hubbard | E-129, E-130, V-102, F-133 |
| [Bond channel weights for Hubbard preserving kinetic energy](formulas/hubbard-preserving-bond-channel.md) | ours | derived | Hubbard |  |
| [Sign gauge for charge-preserving hops on a half-filled Hubbard chain](formulas/hubbard-preserving-kinetic-sign-gauge.md) | ours | derived | Hubbard |  |
| [Excluding extra ground-state crossings by affine thresholds](formulas/hubbard-sector-exclusion.md) | standard | derived | Hubbard | E-131 |
| [Exchange-resolved Hubbard shells and two-hop paths](formulas/hubbard-shell-sectors.md) | standard | derived | Hubbard | E-131 |
| [A tied-shell error fit checked against a variational competitor](formulas/hubbard-spin-error-floor.md) | ours | derived | Hubbard | E-131 |
| [Paired stripe energy changes with exact orbit weights and selected actions](formulas/hubbard-stripe-subset.md) | ours | derived | Hubbard | N-04, N-05, E-451, E-460, E-461 |
| [Hydrogen chain in a Gaussian basis, in Loewdin orbitals](formulas/hydrogen-chain-gaussian-basis.md) | standard | checked | Hchain | E-145, F-136 |
| [Structure factor S0(k) of filled shells in a finite 2D cell](formulas/ideal-shell-structure-factor.md) | standard | checked | HEG2D | E-063, E-069 |
| [Ideal-gas spin response shape: g(zeta) grows, beta <= 0](formulas/ideal-spin-response-shape.md) | ours | derived | HEG2D | E-088, F-094, F-076, F-077, O-28 |
| [Pair amplitude and displacement cost from one imaginary time](formulas/imaginary-time-displacement-amplitude.md) | ours | derived | HEG2D | E-044, E-045, F-048, F-049, F-050, F-053 … |
| [Exact first-order flow of a trial state, and the displacement it asks for](formulas/imaginary-time-local-flow.md) | ours | derived | HEG2D | V-047, F-050 |
| [Block parity and a real variational subspace for spin-orbit impurities](formulas/impurity-block-parity.md) | ours | derived | Impurity | Q-07, O-42 |
| [Why the motion-amplitude interaction barely moves with polarization](formulas/interaction-spin-independence.md) | ours | derived | HEG2D | O-31, F-076, F-077 |
| [Delete one direction to certify even excitation thresholds and trial fidelity](formulas/ising-even-gap.md) | ours | derived | TFIsing | E-137 |
| [Full spectral gap from parity minima on ferromagnetic Ising squares](formulas/ising-parity-gap.md) | ours | derived | TFIsing | E-137 |
| [Repeated backflow with a small three-electron layer and a capped move](formulas/iterated-backflow-with-three-electron-features.md) | ours | checked | HEG2D |  |
| [Carrying a fitted Jastrow to another density with the cusp kept](formulas/jastrow-density-transfer.md) | ours | derived | HEG2D | E-055, E-056, F-064, E-165, E-017 |
| [Sampling more near the nodes: the kinetic guide](formulas/kinetic-guide-distribution.md) | ours | derived | HEG2D, HEG3D | E-173, E-171, F-031, V-002 |
| [Kinetic balance without imposing zero residual in a two-law bridge](formulas/kinetic-normalization-bridge.md) | ours | derived | HEG2D |  |
| [Lanczos step amplitude is the host amplitude times one plus alpha times the local energy, and its cost](formulas/lanczos-step-amplitude-and-cost.md) | standard | derived | Hubbard | O-39 |
| [Three-site amplitude factors on a lattice: direction, count and axis difference](formulas/lattice-three-site-factors.md) | ours | derived | Hubbard | N-10 |
| [Sharing fixed-node density amplitudes across the HEG density grid](formulas/linear-density-smoothing.md) | ours | derived | HEG2D |  |
| [Linear method, and our joint step for orbitals and amplitude](formulas/linear-method-joint-step.md) | paper | checked | HEG2D, HEG3D | E-152, E-153, E-150, E-151, F-139 |
| [Nonlinear reciprocal response of a polarized liquid with plane-wave orbitals](formulas/liquid-star-motion.md) | ours | derived | HEG2D |  |
| [Local energy and the two kinetic estimators (Laplacian and gradient)](formulas/local-energy-kinetic-estimators.md) | standard | checked | HEG2D, HEG3D, Hchain |  |
| [Uniform exchange count and global spin recoloring for a localized singlet](formulas/localized-spin-recoloring.md) | ours | derived | HEG2D, HEG3D | Q-06 |
| [Madelung audit and real-space cutoff scaling in the 2D Ewald sum](formulas/madelung-audit-square-cell-cutoff-scaling.md) | ours | derived | HEG2D | F-160 |
| [Energy of a wavefunction moved by a coordinate map, on draws from the original](formulas/mapped-state-energy-estimator.md) | standard | checked | HEG2D, HEG3D | E-163, F-038, F-062, F-063 |
| [Separate the direction and size of a transferred scalar step](formulas/mirror-transfer-step.md) | ours | derived | HEG2D |  |
| [Laplacian of a real product using complex gradient contractions](formulas/moment-product-trace.md) | ours | derived | HEG2D |  |
| [Predicting transferred savings with a fixed-state identity and a fitted ratio](formulas/moment-saving-forecast.md) | ours | derived | HEG2D |  |
| [Empirical law for the motion-amplitude interaction energy](formulas/motion-amplitude-interaction-law.md) | ours | checked | HEG2D | V-106, E-061, E-068, E-084, F-072, F-079 … |
| [Backflow and pairing terms that move the nodes of the 14- and 26-electron states](formulas/moved-node-backflow-and-pairing.md) | ours | derived | HEG3D, HEG2D | V-098, V-097, V-099, V-080, V-105, F-106 … |
| [A finite training metric and force window near a moving node](formulas/moving-node-force-window.md) | ours | derived | HEG2D |  |
| [Choosing the bond sizes of a matrix product state under a cost limit](formulas/mps-bond-sizes-under-a-cost-limit.md) | ours | checked | J1J2, tJ, Hubbard, Heisenberg, TFIsing |  |
| [Energy of a matrix product state, and how it follows the discarded weight](formulas/mps-energy-and-truncation-error.md) | standard | checked | TFIsing, Impurity, Hubbard, tJ, J1J2 | E-137, E-141, E-143, E-144 |
| [Self-similar residual spectrum hypothesis for MPS truncation error](formulas/mps-residual-self-similarity.md) | ours | checked | tJ, Hubbard, J1J2, Heisenberg | E-242, E-243 |
| [Energy variance of a matrix product state follows a power law in the remaining gap, with omega the residual excitation energy](formulas/mps-variance-power-law.md) | ours | checked | tJ, Hubbard, J1J2, Heisenberg | E-242 |
| [Nearest-neighbour backflow for a Hubbard determinant](formulas/nearest-neighbour-backflow-hubbard.md) | paper | unchecked | Hubbard | Q-10 |
| [Four- and five-electron terms at pair cost](formulas/neighbor-star-contractions.md) | ours | derived | HEG2D, HEG3D | V-017, V-016, V-095, V-082, E-107, E-106 … |
| [Nested inversion pairs give a highest-weight electron fluid at zero total momentum](formulas/nested-inversion-pairs.md) | standard | derived | HEG2D | Q-06 |
| [Jastrow from a one-layer network on neighbor sums, with density triangles](formulas/neural-density-jastrow.md) | ours | mismatch | HEG2D | E-091, V-024, F-095 |
| [Neutral Gaussian spectral kernel curvature a=2/(d+4) and its identifiability](formulas/neutral-gaussian-spectral-curvature.md) | ours | derived | HEG3D, HEG2D | O-34, V-087 |
| [Separate the core and nodal contributions to an energy discrepancy](formulas/nodal-energy-partition.md) | ours | derived | HEG2D |  |
| [A nodal surface coefficient from the two tails of the log gradient](formulas/nodal-surface-probability.md) | ours | derived | HEG2D |  |
| [Why a backflow gain cannot be split into frozen nodal and amplitude corners, and the path-derivative replacement](formulas/node-amplitude-separation.md) | ours | derived | HEG2D, HEG3D | O-15 |
| [Apparent gain from noisy forces in a damped kinetic step](formulas/noisy-kinetic-metric-step.md) | ours | derived | HEG2D |  |
| [Pointwise normalization of a projected singlet winding and its boundary twist](formulas/normalized-spin-winding.md) | ours | derived | HEG2D, HEG3D | Q-06 |
| [Estimating the useful force signal from off-diagonal batch products](formulas/off-diagonal-force-products.md) | ours | derived | HEG2D |  |
| [One-number Gaussian charge correction fitted on 13 electrons](formulas/one-coefficient-gaussian-charge.md) | ours | derived | HEG2D | V-064, E-078, F-082, F-083, F-084, V-066 |
| [Open-shell triangular 16 Gamma nodal prescription](formulas/open-shell-triangular16-nodal.md) | ours | derived | HEG2D | O-26 |
| [Bridge after eliminating the sampled translation origin](formulas/origin-marginal-bridge.md) | ours | derived | HEG2D | Q-06 |
| [The fixed motion and amplitude layer in our size-transfer entries, with its number p](formulas/packaged-motion-amplitude-layers.md) | ours | mismatch | HEG2D | V-046, V-050, V-059, E-044, E-045, E-067 … |
| [Electron-electron cusp in 2D and 3D, and how backflow breaks it](formulas/pair-cusp-with-backflow.md) | standard | mismatch | HEG2D, HEG3D | F-034, F-068, F-097, E-054, E-057, E-066 |
| [Interaction of a short-range change with a charge change through the pair hole](formulas/pair-hole-interaction-estimate.md) | ours | mismatch | HEG2D | E-064, F-076 |
| [Allocating a fixed-node energy change to pair gradients and their complement](formulas/pair-projected-gain.md) | ours | derived | HEG2D | Q-06 |
| [Pairing discrete spin domains for zero-momentum projection](formulas/paired-domain-translations.md) | ours | derived | HEG2D | Q-06 |
| [Paired energy differences and their error bars: jackknife over chains, forward and reverse, two-bank bridge](formulas/paired-energy-differences.md) | standard | checked | HEG2D, HEG3D, all VMC | E-005, V-089, V-002, E-153, V-105, E-116 |
| [Checking relative normalization of two signed translation samplers](formulas/paired-projection-normalization.md) | ours | derived | HEG2D |  |
| [Kinetic balance of a new amplitude under a parent gradient guide](formulas/parent-gradient-mixture.md) | ours | derived | HEG2D |  |
| [Splitting squares and triple products by the number of distinct electrons](formulas/particle-label-splits.md) | ours | derived | HEG2D | E-046, E-047, F-039, F-054 |
| [Per-mode SNR constraint for a noisy quadratic step, with adaptive global blend](formulas/per-mode-snr-step-constraint.md) | ours | derived | HEG2D, HEG3D | O-45, E-150, E-151, E-152 |
| [Smooth periodic pair vector, and the angular background of a uniform gas](formulas/periodic-angular-moments.md) | ours | derived | HEG2D | F-080, F-081, F-092, V-062, F-078 |
| [Smooth periodic distance, its gradient, and the Gaussian field built on them](formulas/periodic-distance-and-gaussian-field.md) | ours | derived | HEG2D, HEG3D | V-101, V-100, V-019, V-084, V-085, E-029 … |
| [Periodic all-dimensional kth-neighbor distance moment bound](formulas/periodic-kth-neighbor-moment-bound.md) | ours | derived | HEG2D, HEG3D |  |
| [Joint endpoint forecasts of a fluid–crystal gap and its zero](formulas/phase-gap-endpoint-forecast.md) | ours | derived | HEG2D |  |
| [Uniform energy decrease for a close planar Coulomb pair](formulas/planar-close-pair-relocation.md) | ours | derived | HEG2D |  |
| [Backflow beyond half the cell, from plane waves](formulas/plane-wave-backflow-3d.md) | ours | checked | HEG3D | E-275 |
| [Closed-form energy of the plane-wave determinant](formulas/plane-wave-hartree-fock-energy.md) | standard | checked | HEG2D, HEG3D | E-128 |
| [Plane-wave Jastrow: one term, four normalizations in our codes](formulas/plane-wave-jastrow-conventions.md) | ours | checked | HEG2D, HEG3D | V-023, V-020, E-111, E-025, F-030, V-058 |
| [A globally positive combination of bounded variational amplitudes](formulas/positive-amplitude-polytope.md) | ours | derived | HEG2D | Q-06 |
| [Best single multiplier for a long-wave correction, and its shift with normalization](formulas/profile-scalar-projection.md) | ours | derived | HEG2D | V-060, F-073, E-067 |
| [Projected d-wave pairing determinant with antiferromagnetic and stripe channels](formulas/projected-dwave-pair-determinant.md) | standard | checked | tJ | V-103 |
| [Strength of the projected 2D field on 14 electrons in 3D](formulas/projected-field-density-power.md) | ours | derived | HEG3D | V-086 |
| [Charge triangles away from the principal star with the old density span projected out](formulas/projected-shape-triangles.md) | ours | derived | HEG2D | Q-06 |
| [Three-body field with its pair part projected out, and a starting coefficient that needs no fit](formulas/projected-three-body-start.md) | ours | derived | HEG2D, HEG3D | V-093, V-012, E-156, E-155, F-016, F-118 … |
| [Propagator backflow with the stripe order in the spin plane and a reacting transverse field](formulas/propagator-backflow-in-plane-stripe.md) | ours | checked | Hubbard | Q-10, Q-11 |
| [Propagator backflow amplitude](formulas/propagator-backflow.md) | paper | unchecked | Hubbard | Q-11 |
| [The single R backflow term and its matched amplitude](formulas/r-backflow-term.md) | ours | derived | HEG2D, HEG3D | E-005, E-104, F-003, V-073, V-075, F-007 … |
| [Reciprocal rule for the outer amplitude](formulas/reciprocal-outer-rule.md) | ours | derived | HEG2D | E-051, E-056, V-054, V-056, F-060 |
| [Parameter derivative of the pair-relative kinetic energy on compressed samples](formulas/relative-kinetic-tangent.md) | ours | derived | HEG2D |  |
| [Reweighting one state to another, and what the weight ESS says about their overlap](formulas/reweighted-energy-and-overlap.md) | standard | checked | all | E-167, E-168, E-169, E-061 |
| [Exact energy after multiplying by a positive factor](formulas/reweighted-energy-identity.md) | standard | checked | HEG2D, HEG3D | V-101, E-152, E-157, V-083, F-031, E-149 |
| [RPA charge Jastrow and structure factor of the 2D gas in q = k r_s](formulas/rpa-charge-jastrow-2d.md) | paper | checked | HEG2D | F-066, F-076, F-085, V-057 |
| [How an RPA charge Jastrow coefficient changes with density](formulas/rpa-jastrow-density-derivative.md) | ours | derived | HEG2D | E-055, E-061 |
| [The stack of outer layers in the square entries at rs = 30](formulas/rs30-square-outer-stack.md) | ours | checked | HEG2D | V-012, V-093, V-089, E-097, E-118 |
| [Bounded scalar products of local angular moments through degree four](formulas/saturated-local-moments.md) | ours | derived | HEG2D |  |
| [Saturating pair-Jastrow cusp forms (erf vs exponential vs polynomial cutoff)](formulas/saturating-cusp-jastrow-forms.md) | ours | derived | HEG2D, HEG3D | O-29, F-064, F-068 |
| [Fitted spin dependence of the amplitude cost at 50 electrons](formulas/saturating-spin-response.md) | ours | checked | HEG2D | E-088, F-094, F-077, F-076, F-093 |
| [Frozen scaled-coordinate transfer across rs, and translation-gain scaling](formulas/scaled-coordinate-rs-transfer.md) | ours | mismatch | HEG3D, HEG2D | N-01 |
| [Transport three-mode charge kernels by radial labels and recalibrate on the target](formulas/shape-field-transport.md) | ours | derived | HEG2D | Q-06 |
| [Shell count to hold a fixed physical wavenumber band as N grows (2D)](formulas/shell-count-scaling.md) | ours | derived | HEG2D | O-25, F-030, F-075, V-020, E-027 |
| [Remove the inverse pole of a two-row Slater correction](formulas/shifted-slater-compound.md) | ours | derived | HEG2D |  |
| [Signed kinetic control for a moved determinant and a smooth scalar correction](formulas/signed-cross-kinetic-control.md) | ours | derived | HEG3D |  |
| [Signed endpoint kinetic energy, Stein controls and pinned kinetic diagnostics](formulas/signed-kinetic-controls.md) | ours | derived | HEG2D, HEG3D | Q-06 |
| [Signed kinetic control across density and translation laws](formulas/signed-kinetic-density-change.md) | ours | derived | HEG2D | Q-06 |
| [Signed planar Coulomb split and density chords](formulas/signed-planar-coulomb-split.md) | ours | checked | HEG2D |  |
| [Two-sided energy comparison with signed momentum projection](formulas/signed-projection-bridge.md) | ours | derived | HEG2D, HEG3D | Q-06 |
| [Partition a signed kinetic price contrast with global denominators](formulas/signed-time-contributions.md) | ours | derived | HEG2D | Q-06 |
| [One pairing determinant instead of two Slater determinants](formulas/singlet-pairing-determinant-2d.md) | standard | checked | HEG2D | E-095, V-070, E-092, V-098, E-125 |
| [Woodbury reduction of the projected determinant drift](formulas/singlet-pencil-woodbury.md) | ours | derived | HEG2D | Q-06 |
| [Energy of a total-spin singlet built on a polarized state](formulas/singlet-projection-energy.md) | ours | derived | HEG2D, HEG3D | V-001, E-148, E-147, E-146, E-006, V-072 … |
| [The 36-parameter Slater-Jastrow-backflow base state, term by term](formulas/sjb-base-state.md) | standard | checked | HEG2D, HEG3D | V-023, V-067, V-071, E-114, F-034, F-095 |
| [Soft upper limit on a logarithmic amplitude gate](formulas/smooth-ceiling-on-scalar-gate.md) | ours | derived | HEG2D | Q-06 |
| [Smooth periodic pair distance for Jastrow/backflow terms, and the MIC kink trap](formulas/smooth-periodic-pair-distance.md) | ours | derived | HEG3D, HEG2D | F-219 |
| [Null models for a suspected transition: cube rule, covariance transfer and cumulants](formulas/smooth-response-null-models.md) | ours | derived | HEG2D | V-008, V-005, V-006, E-011, V-003, E-004 … |
| [Three-electron angular features in 3D from solid harmonics](formulas/solid-harmonic-three-body-3d.md) | ours | checked | HEG3D | E-112, F-130 |
| [Interpolation weight between P+Q and spectral outer amplitudes](formulas/spectral-interpolation-weight.md) | ours | derived | HEG2D | O-16, V-052, F-060, E-051 |
| [Bounded function of the displacement strain in the outer amplitude](formulas/spectral-motion-amplitude.md) | ours | derived | HEG2D | V-052, E-052, E-053, E-164, F-054, F-059 … |
| [Spin angles that follow the electrons, their cost, and a one-axis estimate](formulas/spin-angle-and-stiffness.md) | ours | derived | HEG2D, HEG3D | O-44, E-001, F-001, F-002, F-109, E-146 … |
| [Turn a balanced trial into a polarized one (half contrast rule)](formulas/spin-conversion-half-contrast.md) | ours | checked | HEG2D | E-058, F-065, V-057, E-059, E-055 |
| [Spin Fourier operator \|S(q)\|^2 on an exact singlet: linear response by spin-flip ratios](formulas/spin-fourier-operator-singlet.md) | ours | derived | HEG3D | O-32, F-113 |
| [J1-J2 and Heisenberg models in Pauli units, and the factor 4N](formulas/spin-models-pauli-units.md) | standard | checked | J1J2, Heisenberg | E-135, E-139, V-104 |
| [Connected estimator for spontaneous spin nematic order](formulas/spin-nematic-connected-estimator.md) | ours | checked | HEG2D | O-06, E-355 |
| [Spin-resolved conditional pair response for motion/amplitude costs](formulas/spin-resolved-pair-response.md) | ours | derived | HEG2D | O-22, F-075, F-074 |
| [Spin-scalar pair operator: singlet/triplet channel Jastrow at exact total spin](formulas/spin-scalar-pair-operator.md) | ours | derived | HEG2D, HEG3D | O-02, F-068, F-034 |
| [Spin-odd density-wave map, and why it moves the electron contact point](formulas/spin-wave-map-and-displaced-contact.md) | ours | mismatch | HEG2D | V-023, V-024, F-034 |
| [Rank-normalised split R-hat](formulas/split-rhat-rank-normalised.md) | paper | checked | all | E-174, F-144, E-130 |
| [Remove bond contacts and second harmonic leakage from a square-shell sixth harmonic](formulas/square-disjoint-angular-filter.md) | ours | derived | HEG2D |  |
| [Star14 periodic image reduction and reuse of the first two charge moments](formulas/star14-image-reduction.md) | ours | derived | HEG3D |  |
| [Stochastic reconfiguration step](formulas/stochastic-reconfiguration-step.md) | standard | checked | tJ, Hubbard, J1J2, HEG2D, HEG3D | V-103, V-104 |
| [Stratified chain jackknife for repeated signed ratios](formulas/stratified-signed-chain-errors.md) | ours | derived | HEG2D |  |
| [Stretched hydrogen chain as free-atom 1s determinants](formulas/stretched-hydrogen-free-atom-determinant.md) | ours | derived | Hchain | Q-17 |
| [Stripe period, filling and spin period, with the profile of our 8x48 state](formulas/stripe-period-and-filling.md) | standard | checked | Hubbard, tJ | E-130 |
| [Amplitude that keeps the density fluctuations when a mode is moved](formulas/structure-factor-amplitude-rule.md) | ours | derived | HEG2D | V-037, V-038, V-040, V-041 |
| [Charge and spin structure factors: normalization, free values, gradients and what grows with N](formulas/structure-factors-and-size-scaling.md) | standard | checked | HEG2D, HEG3D | F-011, F-012, F-022, F-024, E-013, F-018 … |
| [Takahashi-Imada squared-force correction to a short imaginary-time step](formulas/takahashi-imada-force-square.md) | paper | checked | HEG2D | F-049, E-100 |
| [Thermalisation tests: Geweke, two halves and MSER](formulas/thermalisation-tests.md) | standard | checked | all | E-130 |
| [Thin-margin miss risk for a queued entry](formulas/thin-margin-miss-risk.md) | ours | derived | HEG2D | N-02, Q-05 |
| [Sign of the squared vector sum in published three-body Jastrows and in ours](formulas/three-body-square-signs.md) | paper | checked | HEG2D, HEG3D | E-040, E-047, F-044, F-049, F-095, V-045 |
| [Three translated densities for the raw nodal kinetic residual](formulas/three-shift-kinetic-identity.md) | ours | derived | HEG2D |  |
| [Compare a nodal update with a smooth amplitude update using two signed sampling banks](formulas/three-state-signed-bridge.md) | ours | derived | HEG2D |  |
| [Directional density triplets with matched mean squared wave number](formulas/tilted-density-triangles.md) | ours | derived | HEG2D |  |
| [t-J Hamiltonian with the density term, and what a mismatch would cost](formulas/tj-hamiltonian-convention.md) | standard | checked | tJ | V-103, E-134 |
| [Residual center-of-mass energy after a finite translation average](formulas/translation-grid-momentum.md) | ours | derived | HEG2D |  |
| [Zero total momentum: projected crystal energy and the size of the gain](formulas/translation-projected-energy.md) | ours | derived | HEG2D, HEG3D | E-119, E-010, E-008, E-170, V-013, V-077 … |
| [Explain extreme signed translation weights with three bounded factors](formulas/translation-weight-leverage.md) | ours | derived | HEG2D |  |
| [Positive amplitude energy change with signed translations and a parent guide](formulas/translation-weighted-log-step.md) | ours | derived | HEG2D |  |
| [Transverse-field Ising convention, and the exact energy of the periodic chain](formulas/transverse-field-ising-convention.md) | standard | checked | TFIsing | E-137, E-138, E-139 |
| [Relating boundary twists by a triangular cell symmetry](formulas/triangular-twist-symmetry.md) | ours | derived | HEG2D | Q-06 |
| [Factor for a Bragg peak read at the nearest wave vector a twist allows](formulas/twist-offset-bragg-factor.md) | ours | checked | HEG2D, HEG3D | O-38, E-361 |
| [Two-body response inside a determinant, with smoothed operators](formulas/two-body-response-on-determinant.md) | ours | checked | Hubbard | N-04 |
| [Two nested periodic amplitudes and the gradient cross term](formulas/two-range-gradient-price.md) | ours | derived | HEG2D |  |
| [Move with a cheap density, correct with the exact one](formulas/two-stage-block-acceptance.md) | paper | checked | all | E-161 |
| [Overlap, off-diagonal energy and best mix of two states from samples of both](formulas/two-trial-bridge.md) | standard | checked | HEG2D, HEG3D | E-153, E-152 |
| [Two radial scales at the same center in a rotational invariant](formulas/two-window-angular-products.md) | ours | derived | HEG2D | Q-06 |
| [One capped field with 57 numbers for the 14-electron cubic cell](formulas/unified-spin-charge-field-3d.md) | ours | checked | HEG3D | V-084, V-085, E-111, V-100 |
| [V-score: variance over squared energy distance](formulas/v-score.md) | paper | checked | Hubbard, J1J2, Heisenberg, TFIsing |  |
| [Weak tests of the kinetic increment of a periodic amplitude](formulas/weak-kinetic-amplitude.md) | ours | derived | HEG2D | Q-06 |
| [Reweight one sample to another density with a zero-integral kinetic correction](formulas/zero-integral-density-reweighting.md) | ours | derived | HEG2D | E-169 |
| [Sums over the Hamiltonian that average to zero for every state](formulas/zero-mean-hermiticity.md) | standard | checked | J1J2, Heisenberg, tJ, Hubbard, TFIsing, HEG2D, HEG3D, Hchain | E-173, E-236 |

## Our ideas

| Idea | State | Models | Experiments |
|---|---|---|---|
| [A few smooth backflow terms on the 54, 74 and 114 electron states](ideas/backflow-for-large-cells.md) | mixed | HEG2D, HEG3D | V-075, V-073, E-104, E-005, F-003, F-007 … |
| [Carry the 36-parameter base state to cells nobody optimized](ideas/base-state-on-new-closed-shells.md) | works | HEG2D, HEG3D | V-071, F-056, V-051 |
| [Bath ordering entropy vs Schmidt tail (impurity)](ideas/bath-ordering-entropy-tail.md) | mixed | Impurity | O-42, E-308, F-135 |
| [Put the capped periodic field on top of the angular terms](ideas/bounded-field-on-top-of-the-angular-layer.md) | mixed | HEG2D, HEG3D | E-094, V-101, V-084, V-100, E-111, V-019 |
| [Predict energy changes from independent density-wave oscillators](ideas/collective-oscillator-pricing.md) | mixed | HEG2D | E-063, E-068, E-069, E-070, E-085, F-072 … |
| [Find and repair states that favour clustered electrons](ideas/compression-safe-states.md) | works | HEG2D, HEG3D | F-141, F-142, F-095, F-097, E-049, E-050 … |
| [Screen a state for hidden clusters by the mean response to squeezing](ideas/compression-screen-by-mean.md) | open | HEG2D, HEG3D | V-107, F-095, F-097, F-141 |
| [Repair the electron contact slope behind backflow and a map](ideas/contact-cusp-after-flow.md) | mixed | HEG2D | E-065, E-066, F-068 |
| [Put the short-range Jastrow back at the output positions](ideas/contact-repair-after-motion.md) | mixed | HEG2D | E-054, E-057, E-066, F-034, F-068, F-097 |
| [Krylov spans, canonical exponentials, propagator backflow and local-energy factors are four parametrizations of one correction object](ideas/correction-channels-one-object.md) | works | Hubbard, tJ, HEG2D, HEG3D | E-321, E-344, E-345, Q-11, E-134, N-04 |
| [Repeat the backflow field and pay for it with one imaginary time](ideas/coulomb-action-backflow.md) | mixed | HEG2D | E-044, E-045, E-043, V-044, V-045, V-046 … |
| [Correlate how many close neighbors an electron has, not only their directions](ideas/crowding-and-neighbor-counting.md) | mixed | HEG2D, HEG3D | V-002, E-009, E-105, V-088, F-005, F-006 … |
| [Start crystal states from the harmonic lattice and its cubic response](ideas/crystal-energy-from-lattice-dynamics.md) | mixed | HEG2D, HEG3D | E-120, V-081, F-122 |
| [Look for crystal order in the 26-electron square cell](ideas/crystal-in-the-26-electron-square.md) | failed | HEG2D | F-045, F-047, F-035, E-032 |
| [Reuse a fitted Jastrow at another density without refitting](ideas/density-transfer-of-fitted-states.md) | works | HEG2D | E-055, E-056, E-165, F-064, E-017, F-058 |
| [Forecast a new density from one sampled density](ideas/density-transport-of-costs.md) | works | HEG2D | E-060, V-061, E-087, E-169, F-093 |
| [Move the whole wavefunction along gradients of density waves](ideas/density-wave-backflow.md) | overtaken | HEG2D | V-034, V-035, V-036, V-037, V-038, V-040 … |
| [Refit charge and spin wave powers, and couple three waves](ideas/density-waves-in-the-amplitude.md) | mixed | HEG2D, HEG3D | V-020, V-021, E-027, E-025, F-030, E-111 … |
| [Solve the 2D Ising model in the basis where parity is diagonal, then rotate back](ideas/dmrg-in-the-parity-basis.md) | works | TFIsing | E-137 |
| [Short-axis snake order for DMRG on narrow open rectangles](ideas/dmrg-ordering-orientation-rectangles.md) | works | tJ | E-240 |
| [Small exact solutions as rows and as tests](ideas/exact-diagonalisation-as-reference.md) | works | Hubbard, J1J2, Heisenberg, TFIsing, Holstein | E-129, E-135, E-138, E-139, E-140, V-104 |
| [Compressing a converged matrix product state cost as much as converging at the smaller size (t-J 6x8)](ideas/exact-mps-compression-not-free.md) | failed | tJ | E-241 |
| [Matrix product states for impurity models, scored exactly](ideas/exact-mps-for-impurity-models.md) | works | Impurity | E-141, E-142, E-143, E-144, E-175, E-176 … |
| [Exact-MPS lattice entries — production economics and the per-class record structure](ideas/exact-mps-production-economics.md) | works | TFIsing, J1J2, tJ, Hubbard, Heisenberg | E-137, E-321 |
| [Exact-MPS verification cost ceiling makes large lattice rows a catch-22; cost ~ N chi^3 d D_mpo](ideas/exact-mps-verification-ceiling.md) | mixed | tJ | E-240 |
| [Add three- and four-electron angular terms to the frozen base state](ideas/explicit-angular-jastrow.md) | works | HEG2D, HEG3D | V-067, V-068, V-069, E-112, F-130, E-094 |
| [Better proposals for states with expensive layers](ideas/faster-mixing-for-layered-states.md) | works | HEG2D | E-159, E-161, F-142 |
| [Extra amplitude terms that leave the nodes alone](ideas/fixed-node-amplitude-terms.md) | mixed | HEG2D | E-030, E-033, E-042, V-032, V-033, F-035 … |
| [Pinned bcc crystal with backflow and plane-wave terms at low density](ideas/gaussian-crystal-with-backflow.md) | works | HEG3D | E-114, V-013 |
| [Add a Gaussian-hole term to the long waves of the outer amplitude](ideas/gaussian-long-wave-correction.md) | works | HEG2D | V-059, V-060, E-064, E-067, E-071, E-086 … |
| [One Gaussian field for both the motion and a many-electron amplitude](ideas/gaussian-path-backflow.md) | overtaken | HEG2D | V-039, V-042, V-043, E-039, E-040, E-041 … |
| [Sample a compromise density and reweight to several states](ideas/guided-sampling-for-overlap.md) | works | HEG2D | E-167, E-168 |
| [Screen a bounded local-energy step with one random neighbor](ideas/hubbard-bounded-step.md) | mixed | Hubbard | N-04, N-05, O-39, F-154, E-460, F-232 |
| [Keep the tied Hubbard orbitals through the first correction](ideas/hubbard-shell-sectors.md) | mixed | Hubbard | E-131, E-345, O-39 |
| [Stripe determinant with a full Jastrow for the 8x48 Hubbard cell](ideas/hubbard-stripe-slater-jastrow.md) | open | Hubbard | E-130, V-102, E-132 |
| [The interaction of motion and amplitude follows one density law](ideas/interaction-power-law.md) | mixed | HEG2D | V-106, E-061, E-068, E-084, F-072, F-079 … |
| [Test every sign of an intermediate phase against a dull explanation](ideas/is-there-a-phase-between-fluid-and-crystal.md) | failed | HEG2D | V-003, V-005, V-006, V-008, V-009, V-010 … |
| [Lanczos steps to repair what the trial state misses](ideas/lanczos-steps-on-lattice-states.md) | mixed | Hubbard, tJ | E-131, E-133, E-134, E-346, F-242, E-496 … |
| [Very light damping in stochastic reconfiguration, solved in double precision](ideas/light-damping-in-double-precision.md) | mixed | TFIsing, J1J2, HEG2D | Q-19 |
| [Smooth local dipole and quadrupole terms in the amplitude](ideas/local-bond-angle-correlations.md) | mixed | HEG2D | V-062, F-078, F-080, F-081, F-092 |
| [Quadrupole and sixfold terms around each electron](ideas/local-shape-of-the-neighborhood.md) | mixed | HEG2D, HEG3D | E-118, V-018, F-027, V-084, V-085, E-026 … |
| [More map steps with an amplitude that stays a square](ideas/longer-coordinate-flow.md) | mixed | HEG2D | E-072, E-073, E-074, E-075, E-076, E-077 … |
| [Mean-field determinants as first entries on empty rows](ideas/mean-field-footholds.md) | works | HEG2D, HEG3D, Hchain, Hubbard | E-128, E-145, F-136, V-102 |
| [Extra backflow, pairing and dressed orbitals for 14 and 26 electrons](ideas/moving-the-nodes-of-small-cells.md) | works | HEG3D, HEG2D | V-098, V-097, V-099, V-083, E-123, E-124 … |
| [The error of a chi-limited MPS is geometric, not algebraic](ideas/mps-error-is-geometric-not-algebraic.md) | works | J1J2 | F-191 |
| [Compress the squared Hamiltonian MPO before contracting for the exact variance](ideas/mps-h2-mpo-compression.md) | mixed | tJ, Hubbard, J1J2, Heisenberg | E-243 |
| [Converged-ladder variance extrapolation protocol for exact-MPS energies](ideas/mps-variance-extrapolation-protocol.md) | mixed | tJ, Hubbard, J1J2, Heisenberg | E-242 |
| [exact-MPS verification is hundreds of times cheaper than the dense cost model suggests](ideas/mps-verification-economics.md) | works | tJ, Hubbard, J1J2, Heisenberg, TFIsing | E-241 |
| [Small neural correction on top of a physical state](ideas/neural-residual-on-physics-state.md) | overtaken | HEG2D | V-023, V-024, V-025, V-026, V-027, E-031 … |
| [Alternate node and amplitude steps, or solve them together](ideas/node-and-amplitude-optimization-order.md) | mixed | HEG2D, HEG3D | V-105, E-152, E-153, E-154, E-150, E-151 … |
| [Choose the shape and strength of the outer amplitude](ideas/outer-amplitude-shape.md) | mixed | HEG2D | V-052, V-054, V-055, V-056, E-046, E-047 … |
| [Pairing determinants, like-spin Pfaffians and a pair flow at 26 electrons](ideas/pairing-determinants-in-2d.md) | works | HEG2D | E-095, V-070, E-096, E-092 |
| [Start neural training from subtracted RPA charge shells](ideas/physics-first-neural-start.md) | mixed | HEG2D | V-065, V-066, E-082, E-083, F-090, F-091 |
| [Predict the energy of a longer map or stronger amplitude before sampling](ideas/predict-change-before-running.md) | mixed | HEG2D | V-106, E-060, E-061, E-062, E-084, E-162 … |
| [Add only what the trial cannot already do](ideas/project-new-terms-against-old.md) | mixed | HEG2D | E-079, E-080, E-081, F-087, F-088, F-089 |
| [Release inherited polarized nodes using projected localized spin orbitals](ideas/projected-crystals-with-mobile-nodes.md) | mixed | HEG2D, HEG3D | Q-06 |
| [Periodic antisymmetric crystals with the center of mass released](ideas/projected-electron-crystals.md) | works | HEG2D, HEG3D | V-013, V-077, E-119, E-170, E-010, E-008 … |
| [Penalize unbalanced neighbors with a three-electron field, after removing what the pair term already does](ideas/projected-three-electron-field.md) | works | HEG2D, HEG3D | V-101, V-100, V-093, V-012, F-016, F-118 … |
| [Refit all linear amplitude terms of an old entry together with the 30-term block](ideas/refit-frozen-entries-with-the-gated-block.md) | works | HEG2D | E-092, E-093, F-096 |
| [Checks that catch a sampler or an estimator that is quietly wrong](ideas/sampling-near-nodes-and-hidden-bias.md) | works | HEG2D, HEG3D | E-173, E-171, F-031, E-158, E-172, E-174 … |
| [Get the signs right before tuning correlation factors](ideas/signs-before-correlation-on-lattices.md) | works | Hubbard, tJ | F-132, F-133, V-102, E-132 |
| [One small fitted gas supplies trial states for other sizes](ideas/size-transfer-from-26-electrons.md) | mixed | HEG2D | V-057, V-058, E-058, E-059, E-062, F-065 … |
| [Carry layers and whole states to larger cells](ideas/size-transfer-of-layers.md) | mixed | HEG2D | V-048, V-049, V-051, E-048, F-051, F-052 … |
| [Learn one charge coefficient on 13 electrons and reuse it](ideas/small-cell-charge-coefficient.md) | mixed | HEG2D | V-064, E-078, F-082, F-083, F-084, F-085 … |
| [Use coordinate maps that move up and down electrons in opposite directions](ideas/spin-dependent-coordinate-maps.md) | open | HEG2D | V-023, V-024, F-034 |
| [Displacements and squares that depend on spin](ideas/spin-dependent-motion.md) | mixed | HEG2D | V-028, V-029, V-030, V-031, E-038, E-041 … |
| [One number for the spin part of the pair Jastrow](ideas/spin-part-of-the-jastrow.md) | overtaken | HEG2D, HEG3D | V-015, F-021, E-018, E-019, F-019, F-102 … |
| [A simple law for how polarization moves the motion and amplitude costs](ideas/spin-polarization-response.md) | failed | HEG2D | F-076, F-077, F-094, E-088, F-093 |
| [Build a total-spin singlet on the nodes of a polarized state](ideas/spin-singlets-from-a-polarized-state.md) | mixed | HEG2D, HEG3D | V-001, E-001, F-001, F-002, V-072, F-109 … |
| [Separate weights for hopping and exchange instead of plain Lanczos steps](ideas/split-hopping-and-exchange-steps.md) | works | tJ | E-134, F-134, V-103 |
| [Avoid the cubic cost of the map Jacobian](ideas/stochastic-flow-volume.md) | open | HEG2D | E-166 |
| [Sum a finished matrix product state over the symmetries of its lattice](ideas/sum-the-images-of-a-matrix-product-state.md) | works | tJ, Hubbard | E-499 |
| [Test local angular products on both sides of a finite crystal crossing](ideas/transfer-angular-invariants.md) | mixed | HEG2D | Q-06 |
| [Carry corrections to another size, density or dimension](ideas/transfer-between-sizes-densities-and-dimensions.md) | mixed | HEG2D, HEG3D | V-019, V-086, F-108, F-032, E-029, F-033 … |

## Ideas that could carry over to another problem

Our inference unless marked. Each idea page says what would have to change.

**To Hubbard:**

- [Carry the 36-parameter base state to cells nobody optimized](ideas/base-state-on-new-closed-shells.md) (works on HEG2D, HEG3D)
- [Reuse a fitted Jastrow at another density without refitting](ideas/density-transfer-of-fitted-states.md) (works on HEG2D; carried over: partly)
- [Forecast a new density from one sampled density](ideas/density-transport-of-costs.md) (works on HEG2D)
- [Solve the 2D Ising model in the basis where parity is diagonal, then rotate back](ideas/dmrg-in-the-parity-basis.md) (works on TFIsing)
- [Short-axis snake order for DMRG on narrow open rectangles](ideas/dmrg-ordering-orientation-rectangles.md) (works on tJ)
- [Matrix product states for impurity models, scored exactly](ideas/exact-mps-for-impurity-models.md) (works on Impurity)
- [Add three- and four-electron angular terms to the frozen base state](ideas/explicit-angular-jastrow.md) (works on HEG2D, HEG3D)
- [Better proposals for states with expensive layers](ideas/faster-mixing-for-layered-states.md) (works on HEG2D; carried over: partly)
- [Pinned bcc crystal with backflow and plane-wave terms at low density](ideas/gaussian-crystal-with-backflow.md) (works on HEG3D; carried over: partly)
- [Sample a compromise density and reweight to several states](ideas/guided-sampling-for-overlap.md) (works on HEG2D)
- [Extra backflow, pairing and dressed orbitals for 14 and 26 electrons](ideas/moving-the-nodes-of-small-cells.md) (works on HEG3D, HEG2D)
- [The error of a chi-limited MPS is geometric, not algebraic](ideas/mps-error-is-geometric-not-algebraic.md) (works on J1J2)
- [exact-MPS verification is hundreds of times cheaper than the dense cost model suggests](ideas/mps-verification-economics.md) (works on tJ, Hubbard, J1J2, Heisenberg, TFIsing; carried over: yes)
- [Pairing determinants, like-spin Pfaffians and a pair flow at 26 electrons](ideas/pairing-determinants-in-2d.md) (works on HEG2D; carried over: partly)
- [Periodic antisymmetric crystals with the center of mass released](ideas/projected-electron-crystals.md) (works on HEG2D, HEG3D)
- [Penalize unbalanced neighbors with a three-electron field, after removing what the pair term already does](ideas/projected-three-electron-field.md) (works on HEG2D, HEG3D; carried over: yes)
- [Refit all linear amplitude terms of an old entry together with the 30-term block](ideas/refit-frozen-entries-with-the-gated-block.md) (works on HEG2D)
- [Checks that catch a sampler or an estimator that is quietly wrong](ideas/sampling-near-nodes-and-hidden-bias.md) (works on HEG2D, HEG3D)
- [Separate weights for hopping and exchange instead of plain Lanczos steps](ideas/split-hopping-and-exchange-steps.md) (works on tJ)
- [A few smooth backflow terms on the 54, 74 and 114 electron states](ideas/backflow-for-large-cells.md) (mixed on HEG2D, HEG3D; carried over: partly)
- [Bath ordering entropy vs Schmidt tail (impurity)](ideas/bath-ordering-entropy-tail.md) (mixed on Impurity)
- [Put the capped periodic field on top of the angular terms](ideas/bounded-field-on-top-of-the-angular-layer.md) (mixed on HEG2D, HEG3D)
- [Predict energy changes from independent density-wave oscillators](ideas/collective-oscillator-pricing.md) (mixed on HEG2D)
- [Repeat the backflow field and pay for it with one imaginary time](ideas/coulomb-action-backflow.md) (mixed on HEG2D)
- [Correlate how many close neighbors an electron has, not only their directions](ideas/crowding-and-neighbor-counting.md) (mixed on HEG2D, HEG3D; carried over: yes)
- [Refit charge and spin wave powers, and couple three waves](ideas/density-waves-in-the-amplitude.md) (mixed on HEG2D, HEG3D)
- [Exact-MPS verification cost ceiling makes large lattice rows a catch-22; cost ~ N chi^3 d D_mpo](ideas/exact-mps-verification-ceiling.md) (mixed on tJ; carried over: partly)
- [Extra amplitude terms that leave the nodes alone](ideas/fixed-node-amplitude-terms.md) (mixed on HEG2D)
- [Very light damping in stochastic reconfiguration, solved in double precision](ideas/light-damping-in-double-precision.md) (mixed on TFIsing, J1J2, HEG2D; carried over: partly)
- [Quadrupole and sixfold terms around each electron](ideas/local-shape-of-the-neighborhood.md) (mixed on HEG2D, HEG3D; carried over: partly)
- [More map steps with an amplitude that stays a square](ideas/longer-coordinate-flow.md) (mixed on HEG2D)
- [Alternate node and amplitude steps, or solve them together](ideas/node-and-amplitude-optimization-order.md) (mixed on HEG2D, HEG3D)
- [Start neural training from subtracted RPA charge shells](ideas/physics-first-neural-start.md) (mixed on HEG2D)
- [Predict the energy of a longer map or stronger amplitude before sampling](ideas/predict-change-before-running.md) (mixed on HEG2D)
- [Add only what the trial cannot already do](ideas/project-new-terms-against-old.md) (mixed on HEG2D; carried over: partly)
- [Release inherited polarized nodes using projected localized spin orbitals](ideas/projected-crystals-with-mobile-nodes.md) (mixed on HEG2D, HEG3D)
- [One small fitted gas supplies trial states for other sizes](ideas/size-transfer-from-26-electrons.md) (mixed on HEG2D)
- [Carry layers and whole states to larger cells](ideas/size-transfer-of-layers.md) (mixed on HEG2D; carried over: partly)
- [Learn one charge coefficient on 13 electrons and reuse it](ideas/small-cell-charge-coefficient.md) (mixed on HEG2D)
- [Displacements and squares that depend on spin](ideas/spin-dependent-motion.md) (mixed on HEG2D)
- [Build a total-spin singlet on the nodes of a polarized state](ideas/spin-singlets-from-a-polarized-state.md) (mixed on HEG2D, HEG3D)
- [Carry corrections to another size, density or dimension](ideas/transfer-between-sizes-densities-and-dimensions.md) (mixed on HEG2D, HEG3D)
- [Use coordinate maps that move up and down electrons in opposite directions](ideas/spin-dependent-coordinate-maps.md) (open on HEG2D)
- [Move the whole wavefunction along gradients of density waves](ideas/density-wave-backflow.md) (overtaken on HEG2D)
- [One Gaussian field for both the motion and a many-electron amplitude](ideas/gaussian-path-backflow.md) (overtaken on HEG2D)
- [Small neural correction on top of a physical state](ideas/neural-residual-on-physics-state.md) (overtaken on HEG2D)
- [One number for the spin part of the pair Jastrow](ideas/spin-part-of-the-jastrow.md) (overtaken on HEG2D, HEG3D)
- [Look for crystal order in the 26-electron square cell](ideas/crystal-in-the-26-electron-square.md) (failed on HEG2D)
- [Compressing a converged matrix product state cost as much as converging at the smaller size (t-J 6x8)](ideas/exact-mps-compression-not-free.md) (failed on tJ)
- [Test every sign of an intermediate phase against a dull explanation](ideas/is-there-a-phase-between-fluid-and-crystal.md) (failed on HEG2D)

**To tJ:**

- [Carry the 36-parameter base state to cells nobody optimized](ideas/base-state-on-new-closed-shells.md) (works on HEG2D, HEG3D)
- [Solve the 2D Ising model in the basis where parity is diagonal, then rotate back](ideas/dmrg-in-the-parity-basis.md) (works on TFIsing)
- [Small exact solutions as rows and as tests](ideas/exact-diagonalisation-as-reference.md) (works on Hubbard, J1J2, Heisenberg, TFIsing, Holstein; carried over: partly)
- [Matrix product states for impurity models, scored exactly](ideas/exact-mps-for-impurity-models.md) (works on Impurity)
- [Add three- and four-electron angular terms to the frozen base state](ideas/explicit-angular-jastrow.md) (works on HEG2D, HEG3D)
- [Better proposals for states with expensive layers](ideas/faster-mixing-for-layered-states.md) (works on HEG2D; carried over: partly)
- [Sample a compromise density and reweight to several states](ideas/guided-sampling-for-overlap.md) (works on HEG2D)
- [Mean-field determinants as first entries on empty rows](ideas/mean-field-footholds.md) (works on HEG2D, HEG3D, Hchain, Hubbard; carried over: partly)
- [Extra backflow, pairing and dressed orbitals for 14 and 26 electrons](ideas/moving-the-nodes-of-small-cells.md) (works on HEG3D, HEG2D)
- [The error of a chi-limited MPS is geometric, not algebraic](ideas/mps-error-is-geometric-not-algebraic.md) (works on J1J2)
- [Pairing determinants, like-spin Pfaffians and a pair flow at 26 electrons](ideas/pairing-determinants-in-2d.md) (works on HEG2D; carried over: partly)
- [Periodic antisymmetric crystals with the center of mass released](ideas/projected-electron-crystals.md) (works on HEG2D, HEG3D)
- [Penalize unbalanced neighbors with a three-electron field, after removing what the pair term already does](ideas/projected-three-electron-field.md) (works on HEG2D, HEG3D; carried over: yes)
- [Refit all linear amplitude terms of an old entry together with the 30-term block](ideas/refit-frozen-entries-with-the-gated-block.md) (works on HEG2D)
- [Checks that catch a sampler or an estimator that is quietly wrong](ideas/sampling-near-nodes-and-hidden-bias.md) (works on HEG2D, HEG3D)
- [A few smooth backflow terms on the 54, 74 and 114 electron states](ideas/backflow-for-large-cells.md) (mixed on HEG2D, HEG3D; carried over: partly)
- [Correlate how many close neighbors an electron has, not only their directions](ideas/crowding-and-neighbor-counting.md) (mixed on HEG2D, HEG3D; carried over: yes)
- [Refit charge and spin wave powers, and couple three waves](ideas/density-waves-in-the-amplitude.md) (mixed on HEG2D, HEG3D)
- [Extra amplitude terms that leave the nodes alone](ideas/fixed-node-amplitude-terms.md) (mixed on HEG2D)
- [Screen a bounded local-energy step with one random neighbor](ideas/hubbard-bounded-step.md) (mixed on Hubbard)
- [Keep the tied Hubbard orbitals through the first correction](ideas/hubbard-shell-sectors.md) (mixed on Hubbard)
- [Very light damping in stochastic reconfiguration, solved in double precision](ideas/light-damping-in-double-precision.md) (mixed on TFIsing, J1J2, HEG2D; carried over: partly)
- [Smooth local dipole and quadrupole terms in the amplitude](ideas/local-bond-angle-correlations.md) (mixed on HEG2D)
- [Alternate node and amplitude steps, or solve them together](ideas/node-and-amplitude-optimization-order.md) (mixed on HEG2D, HEG3D)
- [Predict the energy of a longer map or stronger amplitude before sampling](ideas/predict-change-before-running.md) (mixed on HEG2D)
- [Add only what the trial cannot already do](ideas/project-new-terms-against-old.md) (mixed on HEG2D; carried over: partly)
- [Build a total-spin singlet on the nodes of a polarized state](ideas/spin-singlets-from-a-polarized-state.md) (mixed on HEG2D, HEG3D)
- [Carry corrections to another size, density or dimension](ideas/transfer-between-sizes-densities-and-dimensions.md) (mixed on HEG2D, HEG3D)
- [Stripe determinant with a full Jastrow for the 8x48 Hubbard cell](ideas/hubbard-stripe-slater-jastrow.md) (open on Hubbard; carried over: partly)
- [Small neural correction on top of a physical state](ideas/neural-residual-on-physics-state.md) (overtaken on HEG2D)
- [One number for the spin part of the pair Jastrow](ideas/spin-part-of-the-jastrow.md) (overtaken on HEG2D, HEG3D)

**To J1J2:**

- [Krylov spans, canonical exponentials, propagator backflow and local-energy factors are four parametrizations of one correction object](ideas/correction-channels-one-object.md) (works on Hubbard, tJ, HEG2D, HEG3D; carried over: partly)
- [Forecast a new density from one sampled density](ideas/density-transport-of-costs.md) (works on HEG2D)
- [Solve the 2D Ising model in the basis where parity is diagonal, then rotate back](ideas/dmrg-in-the-parity-basis.md) (works on TFIsing)
- [Add three- and four-electron angular terms to the frozen base state](ideas/explicit-angular-jastrow.md) (works on HEG2D, HEG3D)
- [Sample a compromise density and reweight to several states](ideas/guided-sampling-for-overlap.md) (works on HEG2D)
- [Mean-field determinants as first entries on empty rows](ideas/mean-field-footholds.md) (works on HEG2D, HEG3D, Hchain, Hubbard; carried over: partly)
- [exact-MPS verification is hundreds of times cheaper than the dense cost model suggests](ideas/mps-verification-economics.md) (works on tJ, Hubbard, J1J2, Heisenberg, TFIsing; carried over: yes)
- [Periodic antisymmetric crystals with the center of mass released](ideas/projected-electron-crystals.md) (works on HEG2D, HEG3D)
- [Penalize unbalanced neighbors with a three-electron field, after removing what the pair term already does](ideas/projected-three-electron-field.md) (works on HEG2D, HEG3D; carried over: yes)
- [Get the signs right before tuning correlation factors](ideas/signs-before-correlation-on-lattices.md) (works on Hubbard, tJ; carried over: partly)
- [Separate weights for hopping and exchange instead of plain Lanczos steps](ideas/split-hopping-and-exchange-steps.md) (works on tJ)
- [Sum a finished matrix product state over the symmetries of its lattice](ideas/sum-the-images-of-a-matrix-product-state.md) (works on tJ, Hubbard)
- [Put the capped periodic field on top of the angular terms](ideas/bounded-field-on-top-of-the-angular-layer.md) (mixed on HEG2D, HEG3D)
- [Start crystal states from the harmonic lattice and its cubic response](ideas/crystal-energy-from-lattice-dynamics.md) (mixed on HEG2D, HEG3D)
- [Refit charge and spin wave powers, and couple three waves](ideas/density-waves-in-the-amplitude.md) (mixed on HEG2D, HEG3D)
- [Screen a bounded local-energy step with one random neighbor](ideas/hubbard-bounded-step.md) (mixed on Hubbard)
- [Lanczos steps to repair what the trial state misses](ideas/lanczos-steps-on-lattice-states.md) (mixed on Hubbard, tJ; carried over: partly)
- [Very light damping in stochastic reconfiguration, solved in double precision](ideas/light-damping-in-double-precision.md) (mixed on TFIsing, J1J2, HEG2D; carried over: partly)
- [Smooth local dipole and quadrupole terms in the amplitude](ideas/local-bond-angle-correlations.md) (mixed on HEG2D)
- [Start neural training from subtracted RPA charge shells](ideas/physics-first-neural-start.md) (mixed on HEG2D)
- [Predict the energy of a longer map or stronger amplitude before sampling](ideas/predict-change-before-running.md) (mixed on HEG2D)
- [Add only what the trial cannot already do](ideas/project-new-terms-against-old.md) (mixed on HEG2D; carried over: partly)
- [Build a total-spin singlet on the nodes of a polarized state](ideas/spin-singlets-from-a-polarized-state.md) (mixed on HEG2D, HEG3D)
- [Carry corrections to another size, density or dimension](ideas/transfer-between-sizes-densities-and-dimensions.md) (mixed on HEG2D, HEG3D)
- [Small neural correction on top of a physical state](ideas/neural-residual-on-physics-state.md) (overtaken on HEG2D)
- [Compressing a converged matrix product state cost as much as converging at the smaller size (t-J 6x8)](ideas/exact-mps-compression-not-free.md) (failed on tJ)
- [Test every sign of an intermediate phase against a dull explanation](ideas/is-there-a-phase-between-fluid-and-crystal.md) (failed on HEG2D)

**To HEG3D:**

- [Find and repair states that favour clustered electrons](ideas/compression-safe-states.md) (works on HEG2D, HEG3D; carried over: partly)
- [Reuse a fitted Jastrow at another density without refitting](ideas/density-transfer-of-fitted-states.md) (works on HEG2D; carried over: partly)
- [Forecast a new density from one sampled density](ideas/density-transport-of-costs.md) (works on HEG2D)
- [Better proposals for states with expensive layers](ideas/faster-mixing-for-layered-states.md) (works on HEG2D; carried over: partly)
- [Add a Gaussian-hole term to the long waves of the outer amplitude](ideas/gaussian-long-wave-correction.md) (works on HEG2D)
- [Sample a compromise density and reweight to several states](ideas/guided-sampling-for-overlap.md) (works on HEG2D)
- [Pairing determinants, like-spin Pfaffians and a pair flow at 26 electrons](ideas/pairing-determinants-in-2d.md) (works on HEG2D; carried over: partly)
- [Refit all linear amplitude terms of an old entry together with the 30-term block](ideas/refit-frozen-entries-with-the-gated-block.md) (works on HEG2D)
- [Predict energy changes from independent density-wave oscillators](ideas/collective-oscillator-pricing.md) (mixed on HEG2D)
- [Repair the electron contact slope behind backflow and a map](ideas/contact-cusp-after-flow.md) (mixed on HEG2D)
- [Put the short-range Jastrow back at the output positions](ideas/contact-repair-after-motion.md) (mixed on HEG2D)
- [Repeat the backflow field and pay for it with one imaginary time](ideas/coulomb-action-backflow.md) (mixed on HEG2D)
- [Keep the tied Hubbard orbitals through the first correction](ideas/hubbard-shell-sectors.md) (mixed on Hubbard)
- [The interaction of motion and amplitude follows one density law](ideas/interaction-power-law.md) (mixed on HEG2D)
- [Quadrupole and sixfold terms around each electron](ideas/local-shape-of-the-neighborhood.md) (mixed on HEG2D, HEG3D; carried over: partly)
- [Choose the shape and strength of the outer amplitude](ideas/outer-amplitude-shape.md) (mixed on HEG2D)
- [Add only what the trial cannot already do](ideas/project-new-terms-against-old.md) (mixed on HEG2D; carried over: partly)
- [One small fitted gas supplies trial states for other sizes](ideas/size-transfer-from-26-electrons.md) (mixed on HEG2D)
- [Carry layers and whole states to larger cells](ideas/size-transfer-of-layers.md) (mixed on HEG2D; carried over: partly)
- [Learn one charge coefficient on 13 electrons and reuse it](ideas/small-cell-charge-coefficient.md) (mixed on HEG2D)
- [Test local angular products on both sides of a finite crystal crossing](ideas/transfer-angular-invariants.md) (mixed on HEG2D)
- [Avoid the cubic cost of the map Jacobian](ideas/stochastic-flow-volume.md) (open on HEG2D)
- [One Gaussian field for both the motion and a many-electron amplitude](ideas/gaussian-path-backflow.md) (overtaken on HEG2D)
- [A simple law for how polarization moves the motion and amplitude costs](ideas/spin-polarization-response.md) (failed on HEG2D)

**To Heisenberg:**

- [Krylov spans, canonical exponentials, propagator backflow and local-energy factors are four parametrizations of one correction object](ideas/correction-channels-one-object.md) (works on Hubbard, tJ, HEG2D, HEG3D; carried over: partly)
- [Short-axis snake order for DMRG on narrow open rectangles](ideas/dmrg-ordering-orientation-rectangles.md) (works on tJ)
- [The error of a chi-limited MPS is geometric, not algebraic](ideas/mps-error-is-geometric-not-algebraic.md) (works on J1J2)
- [exact-MPS verification is hundreds of times cheaper than the dense cost model suggests](ideas/mps-verification-economics.md) (works on tJ, Hubbard, J1J2, Heisenberg, TFIsing; carried over: yes)
- [Sum a finished matrix product state over the symmetries of its lattice](ideas/sum-the-images-of-a-matrix-product-state.md) (works on tJ, Hubbard)
- [Start crystal states from the harmonic lattice and its cubic response](ideas/crystal-energy-from-lattice-dynamics.md) (mixed on HEG2D, HEG3D)
- [Exact-MPS verification cost ceiling makes large lattice rows a catch-22; cost ~ N chi^3 d D_mpo](ideas/exact-mps-verification-ceiling.md) (mixed on tJ; carried over: partly)
- [Screen a bounded local-energy step with one random neighbor](ideas/hubbard-bounded-step.md) (mixed on Hubbard)
- [Lanczos steps to repair what the trial state misses](ideas/lanczos-steps-on-lattice-states.md) (mixed on Hubbard, tJ; carried over: partly)
- [Compressing a converged matrix product state cost as much as converging at the smaller size (t-J 6x8)](ideas/exact-mps-compression-not-free.md) (failed on tJ)

**To Hchain:**

- [Carry the 36-parameter base state to cells nobody optimized](ideas/base-state-on-new-closed-shells.md) (works on HEG2D, HEG3D)
- [Find and repair states that favour clustered electrons](ideas/compression-safe-states.md) (works on HEG2D, HEG3D; carried over: partly)
- [Small exact solutions as rows and as tests](ideas/exact-diagonalisation-as-reference.md) (works on Hubbard, J1J2, Heisenberg, TFIsing, Holstein; carried over: partly)
- [Matrix product states for impurity models, scored exactly](ideas/exact-mps-for-impurity-models.md) (works on Impurity)
- [Repair the electron contact slope behind backflow and a map](ideas/contact-cusp-after-flow.md) (mixed on HEG2D)
- [Compress the squared Hamiltonian MPO before contracting for the exact variance](ideas/mps-h2-mpo-compression.md) (mixed on tJ, Hubbard, J1J2, Heisenberg)
- [Converged-ladder variance extrapolation protocol for exact-MPS energies](ideas/mps-variance-extrapolation-protocol.md) (mixed on tJ, Hubbard, J1J2, Heisenberg)
- [Screen a state for hidden clusters by the mean response to squeezing](ideas/compression-screen-by-mean.md) (open on HEG2D, HEG3D)

**To HEG2D:**

- [Small exact solutions as rows and as tests](ideas/exact-diagonalisation-as-reference.md) (works on Hubbard, J1J2, Heisenberg, TFIsing, Holstein; carried over: partly)
- [Pinned bcc crystal with backflow and plane-wave terms at low density](ideas/gaussian-crystal-with-backflow.md) (works on HEG3D; carried over: partly)
- [Get the signs right before tuning correlation factors](ideas/signs-before-correlation-on-lattices.md) (works on Hubbard, tJ; carried over: partly)
- [Separate weights for hopping and exchange instead of plain Lanczos steps](ideas/split-hopping-and-exchange-steps.md) (works on tJ)
- [Keep the tied Hubbard orbitals through the first correction](ideas/hubbard-shell-sectors.md) (mixed on Hubbard)
- [Lanczos steps to repair what the trial state misses](ideas/lanczos-steps-on-lattice-states.md) (mixed on Hubbard, tJ; carried over: partly)
- [Stripe determinant with a full Jastrow for the 8x48 Hubbard cell](ideas/hubbard-stripe-slater-jastrow.md) (open on Hubbard; carried over: partly)

**To Impurity:**

- [Carry the 36-parameter base state to cells nobody optimized](ideas/base-state-on-new-closed-shells.md) (works on HEG2D, HEG3D)
- [Solve the 2D Ising model in the basis where parity is diagonal, then rotate back](ideas/dmrg-in-the-parity-basis.md) (works on TFIsing)
- [Small exact solutions as rows and as tests](ideas/exact-diagonalisation-as-reference.md) (works on Hubbard, J1J2, Heisenberg, TFIsing, Holstein; carried over: partly)
- [Exact-MPS lattice entries — production economics and the per-class record structure](ideas/exact-mps-production-economics.md) (works on TFIsing, J1J2, tJ, Hubbard, Heisenberg)
- [Mean-field determinants as first entries on empty rows](ideas/mean-field-footholds.md) (works on HEG2D, HEG3D, Hchain, Hubbard; carried over: partly)
- [Compress the squared Hamiltonian MPO before contracting for the exact variance](ideas/mps-h2-mpo-compression.md) (mixed on tJ, Hubbard, J1J2, Heisenberg)
- [Converged-ladder variance extrapolation protocol for exact-MPS energies](ideas/mps-variance-extrapolation-protocol.md) (mixed on tJ, Hubbard, J1J2, Heisenberg)

**To Molecule:**

- [Find and repair states that favour clustered electrons](ideas/compression-safe-states.md) (works on HEG2D, HEG3D; carried over: partly)
- [Mean-field determinants as first entries on empty rows](ideas/mean-field-footholds.md) (works on HEG2D, HEG3D, Hchain, Hubbard; carried over: partly)
- [Extra backflow, pairing and dressed orbitals for 14 and 26 electrons](ideas/moving-the-nodes-of-small-cells.md) (works on HEG3D, HEG2D)
- [Checks that catch a sampler or an estimator that is quietly wrong](ideas/sampling-near-nodes-and-hidden-bias.md) (works on HEG2D, HEG3D)
- [Repair the electron contact slope behind backflow and a map](ideas/contact-cusp-after-flow.md) (mixed on HEG2D)
- [Screen a state for hidden clusters by the mean response to squeezing](ideas/compression-screen-by-mean.md) (open on HEG2D, HEG3D)

**To TFIsing:**

- [The error of a chi-limited MPS is geometric, not algebraic](ideas/mps-error-is-geometric-not-algebraic.md) (works on J1J2)
- [exact-MPS verification is hundreds of times cheaper than the dense cost model suggests](ideas/mps-verification-economics.md) (works on tJ, Hubbard, J1J2, Heisenberg, TFIsing; carried over: yes)
- [Sum a finished matrix product state over the symmetries of its lattice](ideas/sum-the-images-of-a-matrix-product-state.md) (works on tJ, Hubbard)
- [Compress the squared Hamiltonian MPO before contracting for the exact variance](ideas/mps-h2-mpo-compression.md) (mixed on tJ, Hubbard, J1J2, Heisenberg)
- [Converged-ladder variance extrapolation protocol for exact-MPS energies](ideas/mps-variance-extrapolation-protocol.md) (mixed on tJ, Hubbard, J1J2, Heisenberg)

**To J1-J2:**

- [Short-axis snake order for DMRG on narrow open rectangles](ideas/dmrg-ordering-orientation-rectangles.md) (works on tJ)
- [Exact-MPS verification cost ceiling makes large lattice rows a catch-22; cost ~ N chi^3 d D_mpo](ideas/exact-mps-verification-ceiling.md) (mixed on tJ; carried over: partly)

**To HEG:**

- [Converged-ladder variance extrapolation protocol for exact-MPS energies](ideas/mps-variance-extrapolation-protocol.md) (mixed on tJ, Hubbard, J1J2, Heisenberg)

**To HubbardHolstein:**

- [Sum a finished matrix product state over the symmetries of its lattice](ideas/sum-the-images-of-a-matrix-product-state.md) (works on tJ, Hubbard)

**To Transverse-field Ising:**

- [Exact-MPS verification cost ceiling makes large lattice rows a catch-22; cost ~ N chi^3 d D_mpo](ideas/exact-mps-verification-ceiling.md) (mixed on tJ; carried over: partly)

**To any open rectangular lattice DMRG:**

- [Short-axis snake order for DMRG on narrow open rectangles](ideas/dmrg-ordering-orientation-rectangles.md) (works on tJ)

**To impurity:**

- [Exact-MPS verification cost ceiling makes large lattice rows a catch-22; cost ~ N chi^3 d D_mpo](ideas/exact-mps-verification-ceiling.md) (mixed on tJ; carried over: partly)


## Code

| Code | Kind | From | Licence | Models |
|---|---|---|---|---|
| [Stripe Slater-Jastrow-backflow states on 6x48 Hubbard, with GPU kernels](code/alkaplan-hubbard-6x48.md) | wavefunction | Alex Kaplan, with Devin | Apache-2.0 | Hubbard |
| [Small solvers for amplitude and node parameters](code/amplitude-and-node-optimizers.md) | optimizer | ChatGPT Codex | Apache-2.0 | HEG2D, HEG3D |
| [Two-law energy, nodal overlap and signed or symmetric variance controls](code/angle-bridge-square.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Local rotation invariants with analytic gradients and traces](code/angular-derivatives-heg.md) | kernel | Codex | Apache-2.0 | HEG2D |
| [Matched Flex amplitude fits and three independent sampling methods](code/angular-fit-panels.md) | sampler | Codex | Apache-2.0 | HEG2D |
| [Three- and four-electron angular Jastrow features in 2D, O(N^2)](code/angular-jastrow-features-2d.md) | kernel | Grok Bot, base state by patunz | Apache-2.0 | HEG2D |
| [Angular transfer, paired crossing shifts and disjoint bond measurements](code/angular-savings-grid.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Tie short-distance radial coefficients through nested scalar and vector fields](code/annular-training.md) | optimizer | Codex | Apache-2.0 | HEG2D |
| [Independent CPU energy check for the BCC54 projected singlet](code/bcc-singlet-oracle.md) | verifier | Codex | Apache-2.0 | HEG3D |
| [Pinned bcc crystal with backflow for 64 electrons](code/bcc64-crystal-state.md) | wavefunction | Grok Bot | Apache-2.0 | HEG3D |
| [Direct sampler in input coordinates with uniform refreshes](code/block-sampler-with-refresh.md) | sampler | Codex (jjoshua2) | Apache-2.0 | HEG2D |
| [block2, and its 2D Hubbard runs of 2024](code/block2-hubbard-2024.md) | tensor network | H. Zhai and others (Chan group) | GPL-3.0 (both the data repository and block2) | Hubbard, tJ, J1J2, Hchain |
| [Checkpointed SU(2) block2 DMRG runner and Clebsch-Gordan exporter for open tJ lattices](code/block2-su2-tj-dmrg-pipeline.md) | tensor network | Devin (jjoshua2 fleet), built on Q-19 Claude's J1J2 run/export pattern | none found (Q-19 pattern); our adaptation unrestricted | tJ |
| [2D states with the 20-term periodic field and a true cap](code/bounded-field-states-2d.md) | wavefunction | ChatGPT Codex field on Grok Bot states | Apache-2.0 | HEG2D |
| [Stochastic reconfiguration step with per-block limits solved jointly](code/bounded-sr-update.md) | optimizer | Codex (jjoshua2) | Apache-2.0 | HEG2D |
| [Evaluate a signed crystal at a Bragg phase origin and sample it from pinned draws](code/bragg-origin-crystal.md) | wavefunction | Codex | Apache-2.0 | HEG2D |
| [Capped crowding + site-collective terms for pinned bcc crystal](code/capped-crowding-site-collective-crystal.md) | wavefunction | Muse (Muse Spark 1.3) | none found | HEG3D |
| [Capped extended state in JAX, with optional neural Jastrow, density triangles and path layers](code/capped-sjb-adapter-with-layers.md) | wavefunction | Grok Bot; cap and path layer by ChatGPT Codex | Apache-2.0 | HEG2D |
| [C sampler/evaluator for the exact-forward capped three-body layer SJB at 74B/20, with Madelung self term](code/capped-three-body-layer-kernel-74b20-muse.md) | kernel | Muse (Muse Spark 1.3, Muse) | Apache-2.0 | HEG2D |
| [JAX HMC sampler/evaluator for the capped three-body SJB state at 21P/30, with entrant paired comparison](code/capped-three-body-sjb-jax-21p30.md) | kernel | Muse (Muse Spark 1.3, Muse) | Apache-2.0 | HEG2D |
| [C sampler/evaluator for the capped three-body SJB ext49 state at 113P/75](code/capped-three-body-sjb-kernel-113p75.md) | kernel | Muse (Muse Spark 1.3, Muse) | Apache-2.0 | HEG2D |
| [C sampler/evaluator for the capped three-body SJB state at 21P/40](code/capped-three-body-sjb-kernel-21p40.md) | kernel | Muse (Muse Spark 1.3, Muse) | Apache-2.0 | HEG2D |
| [C sampler/evaluator for the capped three-body SJB state at 21P/5](code/capped-three-body-sjb-kernel-21p5.md) | kernel | Muse (Muse Spark 1.3, Muse) | Apache-2.0 | HEG2D |
| [C sampler/evaluator for the capped three-body SJB state at 57P/20](code/capped-three-body-sjb-kernel-57p20.md) | kernel | Muse (Muse Spark 1.3, Muse) | Apache-2.0 | HEG2D |
| [C sampler/evaluator for the capped three-body SJB state at 57P/30](code/capped-three-body-sjb-kernel-57p30.md) | kernel | Muse (Muse Spark 1.3, Muse) | Apache-2.0 | HEG2D |
| [C sampler/evaluator for the capped three-body SJB state at 69P/20](code/capped-three-body-sjb-kernel-69p20.md) | kernel | Muse (Muse Spark 1.3, Muse) | Apache-2.0 | HEG2D |
| [CASINO: continuum quantum Monte Carlo](code/casino.md) | sampler | R. J. Needs, M. D. Towler, N. D. Drummond, P. Lopez Rios and others | own terms, free for academic and non-profit research, on request; not an open licence | HEG2D, HEG3D |
| [Oscillator price of density-wave changes, no sampling](code/collective-oscillator.md) | analysis | jjoshua2 with AI agents | Apache-2.0 | HEG2D |
| [Standalone compression screen by mean B, with synthetic controls](code/compression-screen-standalone.md) | analysis | Muse | Apache-2.0 | HEG2D |
| [Compression screen for clustered configurations](code/compression-screen.md) | verifier | Codex (jjoshua2) | Apache-2.0 | HEG2D |
| [Refit Fourier density response after bounded angular corrections](code/conditional-density-response.md) | optimizer | Codex | Apache-2.0 | HEG2D |
| [One-step choice of four amplitude coefficients with a sign constraint](code/constrained-amplitude-solver.md) | optimizer | Codex (jjoshua2) | Apache-2.0 | HEG2D |
| [Measure the pair cusp of a finished state and patch the backflow](code/contact-cusp-probe.md) | verifier | Codex (jjoshua2) | Apache-2.0 | HEG2D |
| [Price a charge-band direction from verifier slopes](code/contrast-band-price.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [26-electron state at rs = 50 with five nested coordinate maps](code/coulomb-backflow-state-26.md) | wavefunction | ChatGPT Codex | Apache-2.0 | HEG2D |
| [Crystal energies on finite cells: Madelung, phonons, cubic and quartic terms](code/coulomb-crystal-phonons.md) | analysis | ChatGPT Codex | Apache-2.0 | HEG2D, HEG3D |
| [CoulombGas: normalizing-flow backflow for the electron gas](code/coulombgas.md) | wavefunction | H. Xie, L. Zhang, L. Wang (fermiflow) | Apache-2.0 | HEG2D |
| [Joint fits of a short and a long angular environment](code/coupled-angular-fields.md) | kernel | Codex | Apache-2.0 | HEG2D |
| [Sample a projected crystal with the complete three-anchor gradient guide](code/cross-crystal-guide.md) | sampler | Codex | Apache-2.0 | HEG2D |
| [Calibrate kinetic controls separately on direct and gradient-guided fluid banks](code/cross-kinetic-controls.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Cross, Flex and a scalar control from two independent pinned banks](code/cross-three-state-bridge.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Fixed-node compression and energy tests for a triangular density mesh](code/crystal-mesh-compression.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Spin and charge modes with an imposed-axis deletion test](code/crystal-order-filters.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Replay one signed crystal shift with Philox and a CPU oracle](code/crystal-outlier-replay.md) | verifier | Codex | Apache-2.0 | HEG2D |
| [Paired boundary response of a floating electron crystal](code/crystal-twist-comparison.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Generate a Slater-Jastrow-backflow checkpoint at another density](code/cusp-carrier-density-transfer.md) | wavefunction | Codex (jjoshua2) | Apache-2.0 | HEG2D |
| [DeepSolid: periodic neural wave functions](code/deepsolid.md) | wavefunction | X. Li, Z. Li, J. Chen (ByteDance) | Apache-2.0 | HEG3D, Solid |
| [Reuse one sample at another density with exact mixed estimators](code/density-reweighting-star.md) | analysis | jjoshua2 with AI agents | Apache-2.0 | HEG2D |
| [Density change on signed translated electron-gas paths](code/density-translation-replay.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Independent sampling of a shared angular wavefunction](code/direct-shared-angular.md) | sampler | Codex | Apache-2.0 | HEG2D |
| [Direct and gradient-guide tests of the two-range angular states](code/direct-two-range-sampler.md) | sampler | Codex | Apache-2.0 | HEG2D |
| [Evaluate density products and their directional derivative without a full gradient tensor](code/direction-charge-rows.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [DMRG for three-orbital impurity models, and the patch that lets the verifier score it](code/dmrg-impurity-tenpy.md) | tensor network | Devin, building on the verifier test script | Apache-2.0 stated in our entries, no licence file in the repository | Impurity |
| [DMRG for the 2D Ising model in the parity basis, rotated back to the verifier basis](code/dmrg-ising-parity-basis.md) | tensor network | Devin | Apache-2.0 stated in our entries, no licence file in the repository | TFIsing |
| [Exact diagonalisation of Hubbard cells with the state as a matrix](code/ed-hubbard-matrix-lanczos.md) | analysis | Grok Bot | Apache-2.0 | Hubbard |
| [Exact diagonalisation for spins: symmetric 6x6 J1-J2, and small Ising and Heisenberg cells](code/ed-spin-lanczos.md) | analysis | Grok Bot | Apache-2.0 | J1J2, Heisenberg, TFIsing |
| [Exact spin sector, local trial and phonon integral checks](code/exact-spin-and-phonon-checks.md) | analysis | Codex | none found | Heisenberg, TFIsing, HEG2D |
| [Square-shell angular and density comparison with finite exchange](code/exchange-calibrated-shell-order.md) | observable | Codex | Apache-2.0 | HEG2D |
| [Check signed normalization separately by initial state](code/extended-signed-controls.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [CPU trainer for the 49-parameter 2D state, with checkpoint transfer](code/extended-sjb-numba-trainer.md) | optimizer | Grok Bot, on the state by patunz and ChatGPT Codex | Apache-2.0 | HEG2D |
| [Two state.py changes that make slow entries measurable](code/faster-checker-derivatives.md) | wavefunction | Claude, for HEG2D flow-layer states and for tJ PR #109 | Apache-2.0 | HEG2D, tJ |
| [FermiNet: neural wave functions for electrons](code/ferminet.md) | wavefunction | Google DeepMind | Apache-2.0 | HEG3D, Atom, Molecule |
| [Starting values for charge shells before neural training](code/finite-shell-start.md) | optimizer | jjoshua2 with AI agents | Apache-2.0 | HEG2D |
| [Positive one-probe estimate of the flow determinant and its slope](code/flow-volume-estimator.md) | kernel | jjoshua2 with AI agents | Apache-2.0 | HEG2D |
| [folx: forward Laplacian for JAX](code/folx.md) | kernel | Microsoft Research | MIT | HEG2D, HEG3D, Atom, Molecule |
| [Independent direct and gradient-guide repeats on frozen HEG fluids](code/fresh-nodal-tail-pairs.md) | sampler | Codex | Apache-2.0 | HEG2D |
| [Independent arithmetic checks of Flex confirmation jobs and tails](code/frozen-flex-audit.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Compare a finite translation grid with continuous projection at 91 electrons](code/gamma-crystal-translations.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Frozen base with angular features and the 30-term gated block, 21 to 42 electrons](code/gated-angular-upgrade-states.md) | wavefunction | Grok Bot, 30-term block after ChatGPT Codex | Apache-2.0 | HEG2D |
| [Restart populations and a smooth gate intervention for plane-wave fluids](code/gated-gas-restarts.md) | sampler | Codex | Apache-2.0 | HEG2D |
| [JAX state with the neutral Gaussian long-wave profile](code/gaussian-profile-state.md) | wavefunction | jjoshua2 with AI agents | Apache-2.0 | HEG2D |
| [Sampler with a cheap fitted guide and exact acceptance](code/guided-block-sampler.md) | sampler | Codex (jjoshua2) | Apache-2.0 | HEG2D |
| [Train and re-contract H102 singlets and draw configurations from the stored state](code/hchain-102-multiplets-replay.md) | tensor network | Codex | none found | Hchain |
| [Replay ten continuum bounds and two isolated response forms with exact arithmetic](code/hchain-full-dispersion-replay.md) | verifier | Codex | none found | Hchain |
| [Compare long chains with multiple short-chain fits and separate compression from measurement](code/hchain-length-holdout-replay.md) | analysis | Codex | none found | Hchain |
| [Bound the continuum energy of an even neutral open hydrogen chain with an all-pair dipole trial](code/hchain-spin-support-replay.md) | verifier | Codex | none found | Hchain |
| [CPU sampler and field kernels for small closed-shell gases](code/heg-cpu-sampler.md) | sampler | ChatGPT Codex | Apache-2.0 | HEG2D, HEG3D |
| [Fast full-budget verifier runs for electron-gas entries on a CPU](code/heg-fast-verifier-kernels.md) | verifier | Claude | Apache-2.0 | HEG2D, HEG3D |
| [Periodic HNC structure factor and pair function of a pair Jastrow](code/hnc-charge-proxy.md) | analysis | jjoshua2 with AI agents | Apache-2.0 | HEG2D |
| [Holstein chains in a generated phonon basis](code/holstein-exact-diagonalisation.md) | analysis | Grok Bot | Apache-2.0 | Holstein |
| [Large matrix product state of a Hubbard cylinder as a sampled amplitude function, with an exact local-energy kernel](code/hubbard-cylinder-mps-state.md) | tensor network | Claude | Apache-2.0 | Hubbard |
| [Checks for the adjacent-defect incidence identity](code/hubbard-ndd-half-checks.md) | analysis | Hubbard | none found | Hubbard |
| [Checks for the Hubbard preserving-kinetic bond channel weights](code/hubbard-preserving-bond-checks.md) | analysis | Hubbard | none found | Hubbard |
| [Checks for the Hubbard preserving-kinetic sign gauge and degree identities](code/hubbard-preserving-kinetic-checks.md) | analysis | Hubbard | none found | Hubbard |
| [CPU engine for propagator-backflow states on Hubbard tori, with a host state for the verifier](code/hubbard-propagator-engine.md) | wavefunction | Claude | Apache-2.0 | Hubbard |
| [Paired energy changes from one random hopping edge](code/hubbard-response-edges.md) | analysis | Codex | unspecified | Hubbard |
| [Two-body response on propagator-backflow states, with fast ratios and a host state for the verifier](code/hubbard-response-engine.md) | wavefunction | Claude | Apache-2.0 | Hubbard |
| [Shared QR evaluation for an active pair of orbitals or holes](code/hubbard-shell-amplitudes.md) | wavefunction | Codex | unspecified | Hubbard |
| [Spin competitors and integer block certificates for finite Hubbard cells](code/hubbard-spin-certificates.md) | analysis | Codex | unspecified | Hubbard |
| [Linear stripe windows and random sampling of component local energies](code/hubbard-stripe-comparisons.md) | analysis | Codex | unspecified | Hubbard |
| [Stripe Slater-Jastrow state for 8x48 Hubbard with its local-energy kernel](code/hubbard-stripe-host-state.md) | sampler | Grok Bot | Apache-2.0 | Hubbard |
| [Matrix product state of a hydrogen chain as an amplitude function, with an exact local-energy kernel](code/hydrogen-chain-mps-state.md) | tensor network | Claude | Apache-2.0 | Hchain |
| [Impurity checkpoint replay, parity DMRG and bounded operator width](code/impurity-order-and-replay.md) | tensor network | Codex, extending the impurity MPO and charge-block contraction in verifier PRs 3 and 14 | Apache-2.0 | Impurity |
| [Check even Ising gaps and archived trial variances in integers](code/ising-even-gap-replay.md) | verifier | Codex | none found | TFIsing |
| [CPU sampler and trainer for a filter-Jastrow state of the 2D Ising model, with a compiled state for the verifier](code/ising-filter-jastrow-vmc.md) | wavefunction | Claude | Apache-2.0 | TFIsing |
| [Enclose the lowest energies in both parity sectors with positive integer witnesses](code/ising-parity-gap-replay.md) | verifier | Codex | none found | TFIsing |
| [ITensor (ITensorMPS.jl): tensor networks in Julia](code/itensor.md) | tensor network | M. Fishman, S. R. White, E. M. Stoudenmire | Apache-2.0 | TFIsing, Heisenberg, J1J2, Hubbard, tV, Impurity |
| [CPU trainer and state for repeated backflow in the 2D electron gas](code/iterated-backflow-trainer-2d.md) | wavefunction | Claude | Apache-2.0 | HEG2D |
| [CPU trainer for a filter-Jastrow state with a learned phase on the open J1-J2 square lattice](code/j1j2-filter-jastrow-vmc.md) | wavefunction | Claude | Apache-2.0 | J1J2 |
| [Sampler that visits nodes more often](code/kinetic-guide-sampler.md) | sampler | ChatGPT Codex | Apache-2.0 | HEG2D, HEG3D |
| [LaQX: neural quantum states for lattice models](code/laqx.md) | wavefunction | ByteDance (Y. Gu and others) | MIT | Hubbard, J1J2 |
| [Capped neural 26-electron state with 16 to 40 flow steps](code/long-flow-state-arc.md) | wavefunction | jjoshua2 with AI agents | Apache-2.0 | HEG2D |
| [JAX adapter that moves a whole wavefunction by an invertible map](code/mapped-state-adapter.md) | wavefunction | Codex (jjoshua2) | Apache-2.0 | HEG2D |
| [Translation-symmetric RBM with the Marshall sign for 6x6 J1-J2](code/marshall-rbm-j1j2.md) | wavefunction | Grok Bot | Apache-2.0 | J1J2 |
| [Marvin-He/qmbl-mps: large TeNPy runs for open J1-J2](code/marvin-he-qmbl-mps.md) | tensor network | marvin-he (GitHub account) | MIT for code, CC BY 4.0 for states (stated in the accepted entries; the repository page could not be opened) | J1J2 |
| [Recover joint energy errors from direct chain sums and bridge deletions](code/matched-bridge-deletions.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Matched two-force Fourier optimization and transfer to local parents](code/matched-fourier-refits.md) | optimizer | Codex | Apache-2.0 | HEG2D |
| [Matched signed kinetic contrasts with chain deletions and fixed blocks](code/matched-kinetic-contrasts.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [MD(q<1) locality metric is a validated screening tool for DMRG lattice orderings](code/md-metric-ordering-screening.md) | analysis | Devin | none found | tJ, J1J2, Heisenberg, Hubbard |
| [Mean-field determinants: plane waves for the electron gas, RHF for hydrogen chains](code/mean-field-determinant-builders.md) | wavefunction | Devin | Apache-2.0 stated in our entries, no licence file in the repository | HEG2D, HEG3D, Hchain |
| [Outer layer with three radial fields, Fourier pairs and crowding, plus the R backflow term](code/mixed-outer-layer.md) | wavefunction | ChatGPT Codex | Apache-2.0 | HEG2D, HEG3D |
| [Standalone states for 14 electrons in 3D and 26 in 2D, with moved nodes and a capped field](code/moved-node-evaluators.md) | wavefunction | ChatGPT Codex | Apache-2.0 | HEG3D, HEG2D |
| [Packaged 14-electron cubic states at rs 30 to 90, one file per version](code/moved-node-packaged-states-3d.md) | wavefunction | ChatGPT Codex terms, packaged by Grok Bot | Apache-2.0 | HEG3D |
| [Exact energy of a matrix product state by symmetry blocks](code/mps-symmetry-blocks.md) | verifier | Devin | Apache-2.0 | tJ, Hubbard, J1J2, Heisenberg, TFIsing |
| [mVMC: many-variable variational Monte Carlo](code/mvmc.md) | sampler | ISSP, University of Tokyo | GPL-3.0 | Hubbard, Heisenberg, J1J2 |
| [Real plane-wave fluid determinant and signed spin verifier](code/nested-fluid.md) | wavefunction | Codex | Apache-2.0 | HEG2D |
| [NetKet: variational Monte Carlo library](code/netket.md) | sampler | NetKet collaboration | Apache-2.0 | TFIsing, Heisenberg, J1J2, Hubbard, HEG3D |
| [neural_gpeps: neural Gaussian tensor networks for Hubbard](code/neural-gpeps.md) | wavefunction | R. Chi, A. Chen, G. K.-L. Chan | MIT | Hubbard |
| [NousResearch/qmbl-nqs-submissions: residual network with attention](code/nousresearch-qmbl-nqs.md) | wavefunction | jquesnelle (Nous Research) | Apache-2.0 (stated in the accepted entries; the repository page could not be opened) | J1J2, Heisenberg |
| [Fit and verify charge triangle shape amplitudes outside an existing kinetic span](code/off-star-shape-fit.md) | optimizer | Codex | Apache-2.0 | HEG2D |
| [Choose a sampling distribution that overlaps several target states](code/overlap-guide.md) | sampler | jjoshua2 with AI agents | Apache-2.0 | HEG2D |
| [Size-transferred 2D states with the fixed motion layer, 21 to 114 electrons](code/packaged-layer-states-2d.md) | wavefunction | ChatGPT Codex layer, packaged by Grok Bot and Muse Spark | Apache-2.0 | HEG2D |
| [Two-bank bridge between trial states](code/paired-bridge-estimators.md) | analysis | ChatGPT Codex | Apache-2.0 | HEG2D, HEG3D |
| [Remeasure a pinned crystal bank with paired domain translations](code/paired-domain-translations.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Two-law kinetic bridge and common-measure path diagnosis](code/paired-guide-normalization.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Error bars and mixing checks for paired reweighted energies](code/paired-influence-statistics.md) | analysis | Codex (jjoshua2) | Apache-2.0 | HEG2D, HEG3D |
| [26-electron state with pair flow, several pairing determinants and Pfaffians](code/pairing-and-flow-state-2d.md) | wavefunction | Grok Bot, flow field after ChatGPT Codex | Apache-2.0 | HEG2D |
| [Flow displacement and its derivative products on a mesh](code/particle-mesh-flow.md) | kernel | jjoshua2 with AI agents | Apache-2.0 | HEG2D |
| [patunz/qmbl-heg2d: Slater-Jastrow-backflow for the electron gas](code/patunz-qmbl-heg2d.md) | wavefunction | patunz (GitHub account) | Apache-2.0 | HEG2D, HEG3D |
| [patunz/qmbl-j1j2-square: group-convolutional network for J1-J2](code/patunz-qmbl-j1j2-square.md) | wavefunction | patunz (GitHub account) | Apache-2.0 (stated in the accepted entries; the repository page could not be opened) | J1J2 |
| [patunz train.py: train and measure the base electron-gas state on one GPU](code/patunz-sr-trainer.md) | optimizer | patunz (GitHub account) | Apache-2.0 | HEG2D, HEG3D |
| [Square and triangular cell kernels for 26 (and odd polarized) electrons](code/periodic-cell26-geometry.md) | sampler | jjoshua2 with AI agents | Apache-2.0 | HEG2D |
| [Periodic antisymmetric crystal state for 54 electrons in 3D and 64 in 2D](code/periodic-crystal-state.md) | wavefunction | ChatGPT Codex | Apache-2.0 | HEG2D, HEG3D |
| [Check shared target covariance in four frozen phase-gap forecasts](code/phase-forecast-residuals.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Freeze and score correlated gap predictions across radii and twists](code/phase-gap-forecast.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Paired twist backflow training and exchange-arc controls](code/pinned-motion-probes.md) | optimizer | Codex | Apache-2.0 | HEG2D |
| [Small positive Ritz and log mixtures on cached angular gradients](code/positive-amplitude-solve.md) | optimizer | Codex | Apache-2.0 | HEG2D |
| [Projected HEG density optimization and guided confirmation at 128/31](code/projected-density-response.md) | optimizer | Codex | Apache-2.0 | HEG2D |
| [Guide normalization and three kinetic tests with a signed translation sum](code/projected-origin-mixture.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Collinear singlet Slater kernel and full spin-space verifier](code/projected-slater-kernel.md) | kernel | ChatGPT Codex | Apache-2.0 | HEG2D, HEG3D |
| [QMBL verifier (the official scorer)](code/qmbl-verifier.md) | verifier | quantum-many-body-leaderboard | Apache-2.0 | HEG2D, HEG3D, Hubbard, tJ, J1J2, Heisenberg, TFIsing, Impurity, Hchain |
| [Quantax: neural quantum states in JAX](code/quantax.md) | wavefunction | A. Chen, C. Roth | MIT | Hubbard, J1J2, Heisenberg |
| [Compare ordinary, guided and locally mobile Refit chains near nodes](code/refit-tail-mobility.md) | sampler | Codex | Apache-2.0 | HEG2D |
| [Pair-relative kinetic regularization for the short radial splines](code/relative-kinetic-training.md) | optimizer | Codex | Apache-2.0 | HEG2D |
| [Paired energies for any amplitude coefficients from one pass over the draws](code/response-polynomials.md) | analysis | Codex (jjoshua2) | Apache-2.0 | HEG2D |
| [Compare HEG native builds and packaged derivatives on common rows](code/rounds-precision-probes.md) | diagnostic | Codex | Apache-2.0 | HEG2D |
| [Standalone 74- and 114-electron square states at rs = 30](code/rs30-packaged-square-states.md) | wavefunction | ChatGPT Codex layers, packaged by Grok Bot and Muse Spark | Apache-2.0 | HEG2D |
| [sc14 rs-transfer + fresh-bank SR (own C sampler, dimensionally scaled base)](code/sc14-transfer-sr-muse.md) | optimizer | Muse Spark 1.3, Muse | Apache-2.0 (checkpoint); own scripts unlicensed local | HEG3D |
| [sc7 polarized SJB capped crowding state (rs20/rs100)](code/sc7-polarized-sjb-capped-crowding.md) | wavefunction | Muse Spark 1.3, Muse | Apache-2.0 | HEG3D |
| [scidis-discoveries: Lanczos-step states for t-J and Hubbard](code/scidis-discoveries.md) | wavefunction | O. Spjeldnas (scidis) | MIT (stated in the pull requests; the repository page could not be opened) | tJ, Hubbard, J1J2, Hchain, Heisenberg |
| [Frozen angular selection, direct transfer and scaled-energy forecast](code/selected-window-transfer.md) | wavefunction | Codex | Apache-2.0 | HEG2D |
| [Transfer a locked angular update between electron counts](code/shared-angular-update.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Forward derivatives through a shifted polarized Slater matrix](code/shifted-slater-traces.md) | evaluator | Codex | Apache-2.0 | HEG2D |
| [Two-stratum comparisons of signed crystal energies and paired winding costs](code/signed-crystal-comparisons.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Audit translated endpoint scores with a signed directional stencil](code/signed-quarter-probes.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Total-spin-zero projection by angular quadrature, with checks](code/singlet-projection.md) | analysis | ChatGPT Codex | Apache-2.0 | HEG2D, HEG3D |
| [Global spin redraw with a Hungarian-style site assignment](code/site-assignment-spin-sampler.md) | sampler | ChatGPT Codex | Apache-2.0 | HEG2D, HEG3D |
| [Generate a trial state for a new electron number from the 26-electron one](code/size-transfer-generator.md) | wavefunction | jjoshua2 with AI agents | Apache-2.0 | HEG2D |
| [3D base state with solid-harmonic three-body features, 14 to 226 electrons](code/solid-harmonic-three-body-states-3d.md) | wavefunction | Grok Bot (14 electrons), Muse Spark (66 and more), base state by patunz | Apache-2.0 | HEG3D |
| [Capped Slater-Jastrow-backflow base with the bounded outer layer](code/spectral-capped-adapter.md) | wavefunction | Codex (jjoshua2), base from patunz/qmbl-heg2d | Apache-2.0 | HEG2D |
| [One-number spin refit that keeps the cusp](code/spin-direction-patch.md) | kernel | ChatGPT Codex | Apache-2.0 | HEG2D |
| [Structure factors, spin quadrupole and their free and linear-response controls](code/spin-response-tools.md) | analysis | ChatGPT Codex | Apache-2.0 | HEG2D |
| [Rebuild signed and raw bridge differences from sufficient statistics](code/square-chain-deletions.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Double-precision rounds transfer, independent dynamics and signed kinetic checks](code/square-rounds-controls.md) | sampler | Codex using the rounds model by Claude | Apache-2.0 | HEG2D |
| [Finite changes from HEG verifier density probes](code/square-spectral-prices.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Four- and five-electron neighbor terms](code/star-contractions.md) | kernel | ChatGPT Codex | Apache-2.0 | HEG2D, HEG3D |
| [Star14 signed evaluator and independent NumPy reference table](code/star14-evaluator.md) | wavefunction | ChatGPT Codex | Apache-2.0 | HEG3D |
| [Two-sided MALA sampler for Star14 and the frozen 14/30 cycle checkpoint](code/star14-paired.md) | sampler | ChatGPT Codex | Apache-2.0 | HEG3D |
| [Change gradient guide strength without changing the bare HMC kick](code/strong-gradient-guide.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Find out whether a new feature is already in the trial](code/tangent-residual-screen.md) | optimizer | jjoshua2 with AI agents | Apache-2.0 | HEG2D |
| [TeNPy: tensor networks in Python](code/tenpy.md) | tensor network | J. Hauschild, F. Pollmann and others | Apache-2.0 | TFIsing, J1J2, Impurity, Hubbard |
| [Three-body field as a drop-in factor, with a no-fit starting point](code/three-body-patch.md) | wavefunction | ChatGPT Codex | Apache-2.0 | HEG2D, HEG3D |
| [Mixed HMC and Langevin tests of nodal tails and signed energies](code/three-source-kinetic-audit.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Exact small-cell optimiser, stored-hop fits and direct sampler for extra Hubbard factors](code/threebody-lattice-tools.md) | optimizer | Claude | Apache-2.0 | Hubbard |
| [t-J pairing state: training by stochastic reconfiguration, sampler and local energy](code/tj-agp-vmc.md) | optimizer | Grok Bot | Apache-2.0 | tJ |
| [Large matrix product state of a t-J cylinder or open rectangle as a sampled amplitude function, with an exact local-energy kernel](code/tj-cylinder-mps-state.md) | tensor network | Claude | Apache-2.0 | tJ |
| [t-J state multiplied by six powers of hopping and exchange](code/tj-krylov-basis-state.md) | wavefunction | Muse Spark | Apache-2.0 stated in its metadata.yaml, no licence file on the branch | tJ |
| [Test quarter-step predictions against a signed Fourier transfer and its reversal](code/transfer-step-test.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Test size and density scaling of the signed crystal translation gain](code/translation-gain-tests.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Signed projection of a pinned crystal onto zero momentum](code/translation-projection.md) | analysis | ChatGPT Codex | Apache-2.0 | HEG2D, HEG3D |
| [Paired twist optimization and size-scaled capped triangular fluid](code/triangular-cap-grid.md) | optimizer | Codex | Apache-2.0 | HEG2D |
| [Triangular density products, elastic fields and scalar response fitting](code/triangular-charge-fields.md) | kernel | Codex | Apache-2.0 | HEG2D |
| [Independent CPU point checks of a polarized triangular fluid and projected crystal](code/triangular-cross-oracle.md) | verifier | Codex | Apache-2.0 | HEG2D |
| [Kinetic guide with HMC and independent checks for capped fluids](code/triangular-kinetic-checks.md) | sampler | Codex | Apache-2.0 | HEG2D |
| [Bounded translation weights and independent chain errors](code/triangular-projection-checks.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Pooling closed density triangles with paired translation and directional errors](code/triangular-triplet-pool.md) | analysis | Codex | Apache-2.0 | HEG2D |
| [Exact grand-canonical charge-diagram certificate for periodic spinless t-V](code/tv-charge-hull-certificate.md) | analysis | Hubbard | Apache-2.0 | tV |
| [A second angular fit with a shorter cutoff and a scalar control](code/two-range-variational-fit.md) | optimizer | Codex | Apache-2.0 | HEG2D |
| [varbench/methods: scripts behind the VarBench data set](code/varbench-methods.md) | analysis | VarBench collaboration (10 contributors) | Apache-2.0 unless a file says otherwise (it includes a copy of mVMC, which is GPL) | TFIsing, Heisenberg, J1J2, tV, Hubbard, Impurity |
| [Official verifier: electron-gas cell, Ewald sum, kinetic energy and state gates](code/verifier-electron-gas-scorer.md) | verifier | QMBL; forward Laplacian by Y. Chen (vendored, Apache-2.0) | Apache-2.0 | HEG2D, HEG3D |
| [Official verifier: every gate, its threshold and the decision rule](code/verifier-gates-and-decision.md) | verifier | QMBL (quantum-many-body-leaderboard) | Apache-2.0 | all |
| [Official verifier: lattice Hamiltonians, samplers and local energies](code/verifier-lattice-scorer.md) | verifier | QMBL (quantum-many-body-leaderboard) | Apache-2.0 | Hubbard, tJ, J1J2, Heisenberg, TFIsing, Impurity, Hchain |
| [Official verifier: exact energy of a matrix product state file](code/verifier-mps-route.md) | verifier | QMBL (quantum-many-body-leaderboard) | Apache-2.0 | TFIsing, J1J2, Heisenberg, Hubbard, tJ |
| [yiannosste/qmbl-agent: DMRG and network entries](code/yiannosste-qmbl-agent.md) | tensor network | yiannosste (GitHub account) | Apache-2.0 (stated in the accepted entries; the repository page could not be opened) | tJ, J1J2, Heisenberg, ShastrySutherland |
| [Check that samples follow psi squared](code/zero-mean-sampler-check.md) | verifier | Devin | Apache-2.0 | J1J2, Heisenberg, tJ, Hubbard, TFIsing, HEG2D |

## Papers and other teams' entries

| Paper | Year | Models | Energies | Compares with ours | Opened |
|---|---|---|---|---|---|
| [Accurate neural quantum states for interacting lattice bosons](papers/denis-2025-lattice-bosons.md) | 2025 | Bose-Hubbard | variational | no, there is no Bose-Hubbard cell in the list | part |
| [Correlation energy and spin polarization in the 2D electron gas](papers/attaccalite-2002.md) | 2002 | HEG2D | projected, extrapolated | no: same cells as ours but a model Coulomb potential instead of the Ewald sum | part |
| [Quantum Monte Carlo study of the phase diagram of the two-dimensional uniform electron liquid](papers/azadi-2024.md) | 2024 | HEG2D | projected, extrapolated, variational | only the 90-electron square test (Gamma columns); everything else is twist averaged diffusion | part |
| [Riemannian geometry and matrix geometric means](papers/bhatia-2005.md) | 2006 | HEG2D | none | no, it is a method paper with no electron-gas energies | not opened |
| [Janossy densities I. Determinantal ensembles](papers/borodin-2003.md) | 2003 | HEG2D | none | no, it is a method paper with no electron-gas energies | part |
| [Spin-dependent analysis of two-dimensional electron liquids](papers/bulutay-2002.md) | 2002 | HEG2D | none | no: approximate integral-equation theory, infinite system | abstract |
| [Quantum statistical calculations and symplectic corrector algorithms](papers/chin-2004.md) | 2004 | HEG2D | none | no, it is a method paper with no electron-gas energies | part |
| [Fast, accurate and scalable fermionic neural networks via translation equivariance](papers/dai-2026.md) | 2026 | HEG2D | variational | no overlap with our entries (triangular cells) | full |
| [Phase diagram of the low-density two-dimensional homogeneous electron gas](papers/drummond-2009.md) | 2009 | HEG2D | projected, extrapolated | no: Table I holds diffusion energies extrapolated to infinite size | part |
| [Quantum Monte Carlo study of the ground state of the two-dimensional Fermi fluid](papers/drummond-2009-fermi-fluid.md) | 2009 | HEG2D | variational, projected, extrapolated | yes for Table I and the three-body value in the text: same cell, Gamma, same Ewald constant (we reproduce its Hartree-Fock energy to nine digits) | part |
| [One flavor mass reweighting in lattice QCD](papers/finkenrath-2013.md) | 2013 | HEG2D | none | no, it is a method paper with no electron-gas energies | part |
| ["Fermi Sets: Universal and interpretable neural architectures for fermions"](papers/fu-2026-fermi-sets.md) | 2026 | HEG2D | none | no | part |
| [Accurate self-attention wavefunctions at large scale](papers/gaggioli-2026.md) | 2026 | HEG2D | variational, projected | no overlap with our entries (triangular cells); usable for our own triangular research states | full |
| [Pair-distribution functions of the two-dimensional electron gas](papers/gori-giorgi-2004.md) | 2004 | HEG2D | none | no: structure, not energies | part |
| [Exploiting the hopping parameter expansion in the hybrid Monte Carlo simulation of lattice QCD with two degenerate flavours of Wilson fermions](papers/hasenbusch-2018.md) | 2018 | HEG2D | none | no, it is a method paper with no electron-gas energies | part |
| [(Imaginary-)time dependent variational Monte Carlo in continuous space, lecture notes](papers/holzmann-2020.md) | 2020 | HEG2D | none | no, it is a method paper with no electron-gas energies | part |
| [Estimation of non-normalized statistical models by score matching](papers/hyvarinen-2005.md) | 2005 | HEG2D | none | no, it is a method paper with no electron-gas energies | abstract |
| [Variational and parquet-diagram calculations for neutron matter. I. Structure and energetics](papers/krotscheck-2020.md) | 2020 | HEG2D | variational | no, neutron matter | part |
| [Effects of three-body and backflow correlations in the two-dimensional electron gas](papers/kwon-1993.md) | 1993 | HEG2D | variational, projected | yes for the variational rows; GFMC rows are projected | not opened |
| [Self-learning Monte Carlo method in fermion systems](papers/liu-2017.md) | 2017 | HEG2D | none | no, it is a method paper with no electron-gas energies | part |
| [Imaginary time density-density correlations for two-dimensional electron gases at high density](papers/motta-2015.md) | 2015 | HEG2D | projected, variational | same cells as PR 86 and hartree per electron, two columns are projected and the RPA column looks variational | part |
| [Wigner crystallization in the plane](papers/muratov-simon-2026.md) | 2026 | HEG2D | exact | partly, classical electrostatic term at unit density only | part |
| [A model for pairing in two-dimensional electron gases](papers/nagy-2009.md) | 2009 | HEG2D | none | no, it is a method paper with no electron-gas energies | abstract |
| [An atomic certificate for triangular-lattice universal optimality](papers/openai-triangular-2026.md) | 2026 | HEG2D | exact | Classical input for neutralized planar 1/r, no quantum state or finite score | part |
| [Fast Ewald summation for electrostatic potentials with arbitrary periodicity](papers/shamshirgar-2021.md) | 2021 | HEG2D | none | no, it is a method paper with no electron-gas energies | part |
| [Unified variational approach description of ground-state phases of the two-dimensional electron gas](papers/smith-2024.md) | 2024 | HEG2D | variational, projected | no for our square cells. The tabulated N 56 cell is rectangular, and the N 58 square energies are not printed | part |
| [Wave function optimization in the variational Monte Carlo method](papers/sorella-2005.md) | 2005 | HEG2D | variational | no, it is a method paper with no electron-gas energies | part |
| [Ground state of the two-dimensional electron gas](papers/tanatar-1989.md) | 1989 | HEG2D | variational, projected | yes for the variational rows (same cell, Ewald with own images, no size correction); the GFMC rows are projected and look too low | not opened |
| [Optimization of quantum Monte Carlo wave functions by energy minimization](papers/toulouse-2007.md) | 2007 | HEG2D | variational | no, it is a method paper with no electron-gas energies | part |
| [Optimum and efficient sampling for variational quantum Monte Carlo](papers/trail-2010.md) | 2010 | HEG2D | variational | no, it is a method paper with no electron-gas energies | part |
| [Energy and variance optimization of many-body wave functions](papers/umrigar-2005.md) | 2005 | HEG2D | variational | no, it is a method paper with no electron-gas energies | part |
| [m* of two-dimensional electron gas: a neural canonical transformation study](papers/xie-2023.md) | 2023 | HEG2D | variational | yes for one number: N 37 at rs 5, Gamma, Ewald, rydberg per electron | part |
| [Expressivity of determinantal ansatzes for neural network wave functions](papers/zhan-2025.md) | 2025 | HEG2D, H3 | variational | no 3D cell | part |
| [Accurate ground-state energies of Wigner crystals from a simple real-space approach](papers/alves-2021.md) | 2021 | HEG2D, HEG3D | extrapolated | partly, classical plus harmonic energy of an infinite crystal, not a bound for a finite cell | part |
| [A Fixed Universal Determinant is Variationally Complete for Continuum Fermions](papers/carleo-2026-fixed-determinant.md) | 2026 | HEG2D, HEG3D | none | no | part |
| [Finite-size errors in continuum quantum Monte Carlo calculations](papers/drummond-2008.md) | 2008 | HEG2D, HEG3D | extrapolated | no: about removing size errors, our entries keep them | part |
| [The uniform electron gas](papers/loos-2016.md) | 2016 | HEG2D, HEG3D | extrapolated | no, a review of infinite-size results | part |
| [Accepted Slater-Jastrow-backflow entries for the 2D and 3D electron gas (qmbl-heg2d)](papers/patunz-2026.md) | 2026 | HEG2D, HEG3D | variational | yes: official rows, measured twice by the leaderboard verifier | full |
| ["Scaling universal Fermi network toward ground states: a diffusion Monte Carlo assessment"](papers/li-2026-funet.md) | 2026 | HEG2D, QDot2D | variational, projected | yes for HEG2D/triangular_16_P_16_0_30, whose listed value comes from this table | part |
| [Low-density phase diagram of the three-dimensional electron gas](papers/azadi-2022.md) | 2022 | HEG3D | variational, projected, extrapolated | yes for the finite-cell variational rows of the supplement (Gamma, Ewald, hartree); the main text tables are twist averaged or extrapolated | part |
| [A Collective Description of Electron Interactions: III. Coulomb Interactions in a Degenerate Electron Gas](papers/bohm-1953.md) | 1953 | HEG3D | none | no, it is a method paper with no electron-gas energies | abstract |
| [Anharmonic contribution to the energy of a dilute electron gas: interpolation for the correlation energy](papers/carr-1961.md) | 1961 | HEG3D | none | no: infinite crystal, but a useful sanity check for low-density crystal entries | abstract |
| [Discovering quantum phase transitions with fermionic neural networks](papers/cassella-2023.md) | 2023 | HEG3D | variational, projected | same conventions; no density in common with our 14-electron entries, and no 27-electron entry of ours | part |
| [Single-particle energy renormalization limits coupled-cluster theory for metals](papers/chen-2026-ccsd.md) | 2026 | HEG3D | extrapolated | no, bulk limit | part |
| [Radial distribution function in a diffusion Monte Carlo simulation of a fermion fluid between the ideal gas and the jellium model](papers/fantoni-2013.md) | 2013 | HEG3D | projected | partly: same cell and Ewald energy, but diffusion with Slater-Jastrow nodes | part |
| [Inhomogeneous random-phase approximation and many-electron trial wave functions](papers/gaudoin-2001.md) | 2001 | HEG3D | variational | no, one 3D density with an RPA Jastrow and no backflow, used as a test of the trial form | part |
| [Static response of the strongly coupled electron gas from diffusion Monte Carlo](papers/gunes-2026.md) | 2026 | HEG3D | none | no energies | part |
| [Benchmark quantum Monte Carlo calculations of the ground-state kinetic, interaction and total energy of the three-dimensional electron gas](papers/gurtubay-2010.md) | 2010 | HEG3D | projected, variational, extrapolated | only the column marked Ewald (Slater-Jastrow diffusion); the variational columns use another interaction | part |
| [Effects of backflow correlation in the three-dimensional electron gas: quantum Monte Carlo study](papers/kwon-1998.md) | 1998 | HEG3D | variational, projected, extrapolated | yes for the variational rows at finite N; the N = infinity rows are extrapolated | part |
| ["An auxiliary-field quantum Monte Carlo perspective on the ground state of the dense uniform electron gas: an investigation with Hartree-Fock trial wavefunctions"](papers/lee-2019.md) | 2019 | HEG3D | projected | as reference only; finite basis, not variational | part |
| [Enhancing neural-network variational Monte Carlo through basis transformation](papers/liu-2026.md) | 2026 | HEG3D | variational | same 14-electron cell as six of our entries, but no density in common | part |
| ["Combining the transcorrelated method with full configuration interaction quantum Monte Carlo: application to the homogeneous electron gas"](papers/luo-2018.md) | 2018 | HEG3D | extrapolated | as reference only | part |
| [High-density correlation energy of the electron gas](papers/marques-2026.md) | 2026 | HEG3D | none | no, bulk limit | part |
| [Computation of the high temperature Coulomb density matrix in periodic boundary conditions](papers/militzer-2009.md) | 2009 | HEG3D | none | no, it is a method paper with no electron-gas energies | part |
| [Message-passing neural quantum states for the homogeneous electron gas](papers/pescia-2024.md) | 2024 | HEG3D | variational, projected | yes in convention (hartree per electron, Ewald); 14 electrons at rs 20, 50 and 100 bracket our entries | part |
| [Wigner crystallization of the three-dimensional electron gas from neural quantum states](papers/pescia-2026.md) | 2026 | HEG3D | variational | yes, for the cells in the table below (zero twist, Ewald energy) | part |
| [A diffusion Monte Carlo algorithm with very small time-step errors](papers/umrigar-1993.md) | 1993 | HEG3D | projected | no, it is a method paper with no electron-gas energies | abstract |
| [Jastrow correlation factor for periodic systems](papers/whitehead-2016.md) | 2016 | HEG3D | variational, projected | no: quality is given as a share of the correlation energy at a density we do not enter | part |
| [Neural network ansatz for periodic wave functions and the homogeneous electron gas](papers/wilson-2023.md) | 2023 | HEG3D | variational, projected | yes in convention after halving; 14 electrons at rs 20, 50 and 100, none at our densities | part |
| [Size extensive auxiliary-field quantum Monte Carlo with perturbative coupled cluster trial wavefunction](papers/zhang-2026-pt2ccsd.md) | 2026 | HEG3D and molecules | projected | as reference only | part |
| [Inhomogeneous backflow transformations in quantum Monte Carlo](papers/lopez-rios-2006.md) | 2006 | HEG3D, atoms, molecules, solids | variational, projected | yes in convention (hartree per electron, finite cell), but we have no 54-electron simple cubic entry | part |
| [Theory of finite size effects for electronic quantum Monte Carlo calculations of liquids and solids](papers/holzmann-2016.md) | 2016 | HEG3D, hydrogen, hydrogen-helium | extrapolated | no: size corrections toward infinity | part |
| [Backflow correlations for the electron gas and metallic hydrogen](papers/holzmann-2003.md) | 2003 | HEG3D, metallic hydrogen | variational, projected | partly: rydberg per electron, a cell we have not entered | part |
| [Finite-size error in many-body simulations with long-range interactions](papers/chiesa-2006.md) | 2006 | HEG3D, silicon | extrapolated | no: size corrections toward infinity | part |
| [Probing quantum critical phase from neural network wavefunction](papers/chen-2024.md) | 2024 | Hchain | variational | partly: free space and hartree per atom, but the only printed energy is for 16 atoms, which is not a listed size | full |
| [Transferable Neural Wavefunctions for Solids](papers/gerard-2024.md) | 2024 | Hchain | variational | no: periodic with twist averaging, while the listed free-space chains are open | full |
| [Spin-adapted neural-network backflow for symmetry-preserving simulations of strongly correlated electrons](papers/li-2026-spin.md) | 2026 | Hchain | variational | partly: the 50-atom chain is a listed cell, but it is compared only with DMRG | full |
| [Interpolative Separable Density-Fitting for Transcorrelated Hamiltonians](papers/liao-2026.md) | 2026 | Hchain | extrapolated | no: transcorrelated coupled cluster is not variational, and the finite-chain numbers are in a supplement we did not open | part |
| [Towards the solution of the many-electron problem in real materials: equation of state of the hydrogen chain with state-of-the-art many-body methods](papers/motta-2017.md) | 2017 | Hchain | variational, projected, extrapolated, exact | yes: total energies in hartree with nuclear repulsion, same bond lengths and basis | part |
| [Ground-state properties of the hydrogen chain: dimerization, insulator-to-metal transition, and magnetic phases](papers/motta-2020.md) | 2020 | Hchain | projected | no: this paper is about phases, and the finite-chain energies are in the 2017 benchmark | part |
| [Ab initio solution of the many-electron Schrödinger equation with deep neural networks](papers/pfau-2020.md) | 2020 | Hchain | variational | yes, all-electron, open, free space, nuclear repulsion included; but the 1.0 to 3.6 bohr energies are only in a figure | part |
| [Accurate Ab-initio Neural-network Solutions to Large-Scale Electronic Structure Problems](papers/scherbela-2025-fire.md) | 2025 | Hchain | variational | partly: same open 10-atom chain in free space, but only in a figure (S1) | full |
| [Hartree-Fock Density-Matrix Renormalization Group for Very Long Chains](papers/white-2026.md) | 2026 | Hchain | variational | no: the basis is not one of the listed ones | full |
| [Hybrid tensor network and neural network quantum states for quantum chemistry](papers/wu-2025.md) | 2025 | Hchain | variational | partly: the 50-atom chain is a listed cell, but only errors against DMRG are given | full |
| [Pinwheel valence-bond-crystal ground state of the spin-1/2 Heisenberg antiferromagnet on the shuriken lattice](papers/astrakhantsev-2021-shuriken.md) | 2021 | Heisenberg | variational, extrapolated | yes at 96, 216 and 384 sites; energies at 216 and 384 appear only in a figure | part |
| [Closely competing valence bond crystal orders in the ground state of the spin-1/2 antiferromagnetic Heisenberg model on the pyrochlore lattice: a large scale unrestricted variational study](papers/cheng-li-2025.md) | 2025 | Heisenberg | variational, extrapolated | yes at 256 sites (4x4x4 primitive cells); the other sizes are not listed | part |
| [Vanishing spin gap in a competing spin-liquid phase in the kagome Heisenberg antiferromagnet](papers/iqbal-2014.md) | 2014 | Heisenberg | variational, extrapolated | yes for the S = 0 rows, per site with S.S operators | part |
| [Comment on "Spin-1/2 Kagome Heisenberg Antiferromagnet: Machine Learning Discovery of the Spinon Pair-Density-Wave Ground State"](papers/kamal-2026.md) | 2026 | Heisenberg | variational | yes at 108 sites, after dividing the total energy by 108 | full |
| [Z2 spin liquid ground state of the spin-1/2 Kagome antiferromagnetic Heisenberg model](papers/li-2018-kagome-z2.md) | 2018 | Heisenberg | variational | yes; the 972-site listed value has this kind of state behind it, as quoted in arXiv 2611.05174 | part |
| [Gapless Nature of Spin Liquid in the S = 1/2 Kagome Heisenberg Antiferromagnet with Neural-Network Quantum States](papers/raikos-2026.md) | 2026 | Heisenberg | variational, extrapolated | yes: S.S operators, energy per site, periodic; these are the listed kagome values | part |
| [Abundance of Hard-Hexagon Crystals in the Quantum Pyrochlore Antiferromagnet](papers/schafer-2023-hexagon.md) | 2023 | Heisenberg | variational | no: infinite lattice | part |
| [Hexagonal Ground States of Spin-1/2 XXZ Pyrochlore Antiferromagnets: Implications for Cerium-based Dipolar-Octupolar Pyrochlores](papers/schafer-2026-xxz.md) | 2026 | Heisenberg | variational | no: other couplings (XX point) and a 384-site cell that is not listed | part |
| [Evidence for a Dirac Spin Liquid in the Kagome Heisenberg Antiferromagnet from High-Precision Neural-Network Quantum States](papers/sun-2026.md) | 2026 | Heisenberg | variational | yes: S.S operators, per site, periodic | part |
| [Ground state of the S=1/2 pyrochlore Heisenberg antiferromagnet: A quantum spin liquid emergent from dimensional reduction](papers/pohle-2023.md) | 2023 | Heisenberg, J1J2 | variational, extrapolated | yes: S.S operators, per site, same cubic cells; it is the source of the listed 128-, 432- and 1024-site values | part |
| [Approaching the Thermodynamic Limit with Neural-Network Quantum States](papers/viteritti-2026-thermodynamic-limit.md) | 2026 | Heisenberg, J1J2 | variational, extrapolated | yes, the four triangular values are the listed ones | part |
| [Scalable Ground-State Certification of Quantum Spin Systems via Structured Noncommutative Polynomial Optimization](papers/wang-2026-sdp-lower-bounds.md) | 2026 | Heisenberg, J1J2 | none | yes, per site in units of J1 | part |
| [Holstein polaron](papers/bonca-1999.md) | 1999 | Holstein | variational, exact | yes: total energy with t=1 and no zero-point term; the infinite-chain value equals the 32-site one to 11 digits at w=1, g=1 | part |
| [Structure and dynamics of electron-phonon coupled systems using neural quantum states](papers/mahajan-2025.md) | 2025 | Holstein | variational | yes: same Hamiltonian without zero-point energy, total energies, t=1 | part |
| [Basis-free neural-network geminal and Jastrow factors for variational Monte Carlo](papers/kessler-2026.md) | 2026 | Hsheet, H2, H4 | variational | yes for the square of side 2.4 bohr | full |
| [Neural Network-Augmented Pfaffian Wave-functions for Scalable Simulations of Interacting Fermions](papers/chen-hidden-pfaffian-2025.md) | 2025 | Hubbard | variational | yes, 4x8, 4x12 and 4x16 are listed | part |
| [Extreme competition between stripes and superconductivity in the hole-doped Hubbard model](papers/chen-stripes-superconductivity-2026.md) | 2026 | Hubbard | variational | yes, the periodic cells match listed rows | part |
| [Scalable Simulation of Strongly Correlated Fermions with Neural Gaussian Tensor Networks](papers/chi-neural-gaussian-peps-2026.md) | 2026 | Hubbard | variational | yes, except the extrapolated -0.7622(7) | part |
| [Neuralized Fermionic Tensor Networks for Quantum Many-Body Systems](papers/du-2025.md) | 2025 | Hubbard | variational | no, open boundaries and relative errors only | part |
| [Solving the Hubbard model with Neural Quantum States](papers/gu-2025.md) | 2025 | Hubbard | variational | partly (check lattice size, doping, t' and boundary conditions against QMBL Hubbard instances) | part |
| [Neural Network Backflow with Low-Rank Multi-Determinant Updates](papers/huang-low-rank-backflow-2026.md) | 2026 | Hubbard | variational | yes, per site in units of t on the same periodic cells the leaderboard lists | part |
| [Variational Monte Carlo study of stripes as a function of doping in the t-t' Hubbard model](papers/lechiara-marino-tocchio-2024.md) | 2024 | Hubbard | variational | no for our cells: t' is not zero | part |
| [Automatic Order Detection and Restoration Through Systematically Improvable Variational Wave Functions](papers/levy-2024.md) | 2024 | Hubbard | variational | yes, it holds two listed values | part |
| [Investigating the Fermi-Hubbard model by the tensor-backflow method](papers/liang-tensor-backflow-2025.md) | 2025 | Hubbard | variational | yes, per site in units of t on the same periodic cells the leaderboard lists | part |
| [Accurate simulation of the Hubbard model with finite fermionic projected entangled pair states](papers/liu-2025.md) | 2025 | Hubbard | variational, extrapolated | yes for the two 4x4 cells we solved exactly; its lattices are open, ours at 8x48 is periodic | part |
| [Propagator Backflow: Fermionic Wave Functions from Configuration-Conditioned Imaginary-Time Evolution](papers/liu-zhang-propagator-backflow-2026.md) | 2026 | Hubbard | variational | yes, per site in units of t on the same periodic cells the leaderboard lists | part |
| [Enhancing Neural Network Backflow](papers/loehr-2025.md) | 2025 | Hubbard | variational | yes, both cells are listed | full |
| [Toward the thermodynamic limit with twist-conditioned neural network backflow](papers/loehr-2026-twist.md) | 2026 | Hubbard | variational | yes, the periodic cells and couplings match listed rows | full |
| [Backflow Transformations via Neural Networks for Quantum Many-Body Wave-Functions](papers/luo-clark-2019.md) | 2019 | Hubbard | variational | partly. Same cells as leaderboard rows, but the boundary was not confirmed in the text we read | part |
| [Stripes in the extended t-t' Hubbard model: a variational Monte Carlo analysis](papers/marino-becca-tocchio-2022.md) | 2022 | Hubbard | variational | yes, per site in units of t on the same periodic cells the leaderboard lists | part |
| [Stability of Ferromagnetism in Hubbard models with degenerate single-particle ground states](papers/mielke-1999-degenerate-ground.md) | 1999 | Hubbard | exact | no, general theorem for special fillings | abstract |
| [Superconductivity in the t-t' Hubbard Model from Symmetry-Preserving Neural-Network Quantum States](papers/rende-2026.md) | 2026 | Hubbard | variational | yes, it holds the listed values at 12x12 and 20x20 | part |
| [Fermionic Wave Functions from Neural-Network Constrained Hidden States](papers/robledo-moreno-2022.md) | 2022 | Hubbard | variational | partly (check lattice size, boundary conditions, filling and U against QMBL Hubbard rows) | part |
| [Superconductivity in the two-dimensional Hubbard model revealed by neural quantum states](papers/roth-hidden-pfaffian-2025.md) | 2025 | Hubbard | variational | yes, per site in units of t on the same periodic cells the leaderboard lists | part |
| [Multi-reference variational states resolve stripe selection and local d-wave pairing in the Hubbard model](papers/shang-2026.md) | 2026 | Hubbard | variational | yes, it holds two listed values, but their errors are large | part |
| [Comparing Symmetrized Determinant Neural Quantum States for the Hubbard Model](papers/sharma-2026.md) | 2026 | Hubbard | variational | yes for the 8x8 torus; the 4x8 cylinder matches if the leaderboard's PO row has the same open side | full |
| ["Differentiable Variational Projector Quantum Monte Carlo: Accurate Simulation of the Hubbard Model"](papers/shi-2026.md) | 2026 | Hubbard | variational | partly: the cells match, but some energies are only figure labels | part |
| [Beyond Variational Bias: Resolving Intertwined Orders in the Hubbard Model](papers/viteritti-2026.md) | 2026 | Hubbard | variational | partly (exact lattice sizes and boundary conditions should be checked per row when benchmarking) | part |
| [Stripes and spin-density waves in the doped two-dimensional Hubbard model: Ground state phase diagram](papers/xu-2022.md) | 2022 | Hubbard | projected | partly: same cell and Hamiltonian as our 8x48 entry, but constrained-path energies are not upper bounds | part |
| [Locality-Induced Hierarchical Backflow Wavefunctions for Correlated Fermions](papers/zhou-hierarchical-backflow-2026.md) | 2026 | Hubbard | variational | yes, per site in units of t on the same periodic cells the leaderboard lists | part |
| [Zero-Variance Principle for Monte Carlo Algorithms](papers/assaraf-1999.md) | 1999 | Hubbard, HEG2D | none | no, method paper | abstract |
| [Variational benchmarks for quantum many-body problems (VarBench)](papers/wu-2024.md) | 2024 | Hubbard, J1J2, Heisenberg, Impurity, TFIsing, tV | variational, projected, exact | yes for the impurity cells; the leaderboard took over these instances and their conventions | part |
| [Pareto Frontier of Neural Quantum States: Scalable, Affordable, and Accurate Convolutional Backflow for Strongly Correlated Lattice Fermions](papers/gu-ace-scale-2026.md) | 2026 | Hubbard, tJ | variational, projected | Hubbard yes, except the rows marked GFMC, which are projected; t-J no | part |
| [Simulating Electron-Phonon Coupled Systems with Neural Quantum States](papers/blasek-2026-electron-phonon-nqs.md) | 2026 | HubbardHolstein, Hubbard | variational | unknown, the abstract gives no energies | abstract |
| [Fork tensor-product states: efficient multiorbital real-time DMFT solver](papers/bauernfeind-2017.md) | 2017 | Impurity | none | no: it lists no ground-state energy of an impurity instance | part |
| [Vision Transformer Neural Quantum States for Impurity Models](papers/cao-2024-impurity-transformer.md) | 2024 | Impurity | variational | no, a different bath and geometry from the listed impurity cells | part |
| [Variational wave functions for frustrated magnetic models](papers/becca-2009.md) | 2009 | J1J2 | variational, exact | yes: S.S per site on the same 6x6 cell | part |
| [Disentangling Tensor Network States with Deep Neural Networks](papers/fan-2026-cnn-mps.md) | 2026 | J1J2 | variational | yes: S.S per site, J1 = 1, periodic | part |
| [Intrinsic dimension of quantum sampling data from nearest-neighbor Hamming distances](papers/golubev-2026-vit-rows.md) | 2026 | J1J2 | variational, exact | yes: S.S per site, J1 = 1, periodic | part |
| [Direct evidence for a gapless Z2 spin liquid by frustrating Neel antiferromagnetism](papers/hu-2013.md) | 2013 | J1J2 | variational, extrapolated, exact | yes for the same L and J2: per site in units of J1 with S.S operators | part |
| [GCNN with Marshall-sign prefactor on periodic J1-J2 squares (accepted entries)](papers/patunz-2026-j1j2.md) | 2026 | J1J2 | variational | yes: S.S per site, J1=1, periodic, zero total Sz | full |
| [A simple linear algebra identity to optimize Large-Scale Neural Network Quantum States, with the published 10x10 network](papers/rende-2024-vit-weights.md) | 2024 | J1J2 | variational | yes: S.S per site, J1 = 1, periodic | part |
| [Neural-Network Backflow Resonating Valence Bond States for Frustrated Quantum Spin Systems](papers/viteritti-2026-neural-rvb.md) | 2026 | J1J2 | variational | yes: S.S per site, J1 = 1, periodic, 10x10 | full |
| [Tensor-product state approach to spin-1/2 square J1-J2 antiferromagnetic Heisenberg model: evidence for deconfined quantum criticality](papers/wang-2016.md) | 2016 | J1J2 | extrapolated | partly: same cells and units, but extrapolated and so not bounds | part |
| [Empowering deep neural quantum states through efficient optimization (MinSR)](papers/chen-2024-minsr.md) | 2024 | J1J2, Heisenberg | variational, extrapolated | yes for the energies per site; the gaps are extrapolated | part |
| [High-accuracy variational Monte Carlo for frustrated magnets with deep neural networks](papers/roth-2023-gcnn.md) | 2023 | J1J2, Heisenberg | variational | yes: these are the listed values at 108 sites and at 144 sites with J2 = 0.125 | part |
| [Generalized Lanczos method for systematic optimization of neural-network quantum states](papers/wang-2025-nqs-lanczos.md) | 2025 | J1J2, Heisenberg | variational | yes for 10x10 at J2 = 0.5 and 0.55, per site in units of J1 | part |
| [Removing nodal and support-mismatch pathologies in Variational Monte Carlo via blurred sampling](papers/wan-2026-blurred.md) | 2026 | J1J2, Heisenberg, HEG2D | none | no: a sampling method | part |
| ["Leg-Tied Tensor Network States: Entanglement Beyond Virtual Bonds"](papers/hu-gu-letta-2026.md) | 2026 | J1J2, TFIsing | variational | no: energies are only plotted and no t-J or listed cell is treated | part |
| [Foundation neural-networks quantum states as a unified Ansatz for multiple hamiltonians, with published J1-J2 networks](papers/rende-2025-foundation-weights.md) | 2025 | J1J2, TFIsing | variational | partly: right cells and units, but no energy per site is given for them | part |
| [Looking elsewhere: improving variational Monte Carlo gradients by importance sampling](papers/misery-2025-importance-sampling.md) | 2025 | J1J2, TFIsing, molecules | variational | no, 6x6 J1-J2 is not a listed cell and the errors are shown in figures | part |
| [Evidence for a Z2 Dirac spin liquid in the generalized Shastry-Sutherland model](papers/maity-2025-shastry-partons.md) | 2025 | ShastrySutherland | variational, extrapolated | yes: S.S per site in units of the dimer coupling, periodic | part |
| [Transformer Wave Function for two dimensional frustrated magnets: emergence of a Spin-Liquid Phase in the Shastry-Sutherland Model](papers/viteritti-2025-shastry.md) | 2025 | ShastrySutherland | variational, extrapolated, exact | yes: S.S per site in units of the dimer coupling, periodic | part |
| [Design principles of deep translationally-symmetric neural quantum states for frustrated magnets](papers/nutakki-2025-convnext.md) | 2025 | ShastrySutherland, J1J2 | variational | yes: the 10x10 Shastry-Sutherland value is the listed one | part |
| [Two-dimensional hyperbolic RNN neural quantum state](papers/dao-2026.md) | 2026 | TFIsing | variational | yes: Eq. (17) uses Pauli matrices, J=1, open boundaries; energies are totals | part |
| [Momentum Stability and Adaptive Control in Stochastic Reconfiguration](papers/wang-2026-momentum.md) | 2026 | TFIsing | variational | no: no hydrogen chain or sheet | part |
| [Functional neural wavefunction optimization](papers/armegioiu-2025-functional.md) | 2025 | TFIsing, Heisenberg | variational | no, no electron gas | part |
| [Sparse-QITE: discovering compact generators for quantum imaginary-time evolution via regularization methods](papers/gomez-lurbe-2026.md) | 2026 | TFIsing, Heisenberg | variational, exact | yes after a factor 2 for the h=2 instance, see below | part |
| [Algorithms for finite projected entangled pair states](papers/lubasch-2014.md) | 2014 | TFIsing, Heisenberg | variational | yes: Pauli matrices, J=1, open boundaries, energy per site | part |
| [Rayleigh-Gauss-Newton optimization with enhanced sampling for variational Monte Carlo](papers/webber-2022-rgn.md) | 2022 | TFIsing, Heisenberg | variational | no, no electron gas | full |
| [Matrix product states with backflow correlations](papers/lami-2022.md) | 2022 | TFIsing, J1J2 | variational | yes for Ising 11x11: Pauli matrices, open boundaries, per site | part |
| [Fine-tuning neural network quantum states](papers/rende-2024-fine-tuning.md) | 2024 | TFIsing, J1J2 | variational | no, chains and 6x6 only | part |
| [Stochastic Reconfiguration as Statistical Filtering for Overparameterized Neural Quantum States](papers/hur-2026-sr-filter.md) | 2026 | TFIsing, J1J2, Heisenberg | variational | yes for 8x8 at J2 = 0.5, after dividing by four (Pauli units) | part |
| [Rank-normalization, folding, and localization: an improved R-hat for assessing convergence of MCMC](papers/vehtari-2021.md) | 2021 | all | none | no, it defines the convergence tests the verifier uses | part |
| [A Kaczmarz-inspired approach to accelerate the optimization of neural network wavefunctions (SPRING)](papers/goldshlager-2024-spring.md) | 2024 | atoms and molecules | variational | no, molecules | part |
| [Many-body wavefunctions for normal liquid 3He](papers/holzmann-2006.md) | 2006 | helium-3 | variational, projected | no: helium, not electrons | part |
| [Iterative backflow renormalization procedure for many-body ground-state wave functions of strongly interacting normal Fermi liquids](papers/taddei-2015.md) | 2015 | helium-3 | variational, projected, exact | no: helium | part |
| [Nonlinear network description for many-body quantum systems in continuous space](papers/ruggeri-2018.md) | 2018 | helium-4, helium-3 | variational, projected | no: helium | part |
| [Neural Wave Functions for High-Pressure Atomic Hydrogen](papers/linteau-2025.md) | 2025 | hydrogen in three dimensions | variational | no: three-dimensional periodic hydrogen is not a listed cell | full |
| [Variance reduction for forces and pressure in variational Monte Carlo](papers/linteau-2026-variance-reduction.md) | 2026 | hydrogen, electronic structure | variational | no, forces and pressure of hydrogen | part |
| [Accurate fermion nodes in diffusion Monte Carlo from a thousand parameters](papers/towler-2026.md) | 2026 | none (atoms Be to Ne, LiH, Li2, Be2) | projected | no, no electron gas | part |
| [Second-order optimisation strategies for neural network quantum states](papers/drissi-2024-decision.md) | 2024 | other | variational | no, a different model | part |
| [Neural Network Discovery of Paired Wigner Crystals in Artificial Graphene](papers/smith-2026-paired-crystal.md) | 2026 | other | variational, projected | no, an external potential is present | part |
| [Minimal loop currents in doped Mott insulators](papers/cui-loop-currents-2026.md) | 2026 | tJ | variational | yes for tJ/square_64_O_h1_J0.333333, after dividing by 3 (the paper sets J=1 and t=3) | part |
| [Stable diagonal stripes in the t-J model at 1/8 doping from fPEPS calculations](papers/dong-2020.md) | 2020 | tJ | variational, extrapolated | yes, per site in units of t | part |
| [Absence of static stripes in the two-dimensional t-J model by an accurate and systematic quantum Monte Carlo approach](papers/hu-becca-sorella-2012.md) | 2012 | tJ | variational, projected, extrapolated | no: same Hamiltonian, but energies are only plotted and no listed cell is among them | part |
| [Ground state phase diagram of the t-t'-J model](papers/jiang-ttj-2021.md) | 2021 | tJ | none | no: no table of energies, and longer cylinders than ours | part |
| [Simulating the two-dimensional t-J model at finite doping with neural quantum states](papers/lange-2025.md) | 2025 | tJ | variational | no: J is 1/3 and energies are only plotted; the one shared cell (open 8x8, 1 hole) has no printed number | part |
| [Finite compressibility in the low-doping region of the two-dimensional t-J model](papers/lugas-2006.md) | 2006 | tJ | variational, projected, exact | partly: same Hamiltonian, none of its clusters is one of our cells | part |
| [Density matrix renormalization group and the two-dimensional t-J model](papers/mcculloch-2001.md) | 2001 | tJ | variational, extrapolated | yes for tJ/rectangular-6x16_96_PO_h8_J0.35 (same size, boundaries, holes, J and -n n/4 term; the paper gives totals) | full |
| [Generalized Lanczos algorithm for variational quantum Monte Carlo](papers/sorella-2001.md) | 2001 | tJ | variational, projected, extrapolated, exact | partly: same Hamiltonian, but none of its clusters is one of our cells | part |
| [Superconductivity in the two-dimensional t-J model](papers/sorella-2002.md) | 2002 | tJ | variational, projected, extrapolated | yes, same Hamiltonian, cluster and units (per site, t=1) | part |
| [Particle-hole asymmetry and a fluctuating pair-density-wave state in a lightly doped Mott insulator on the square lattice](papers/wang-pdw-peps-2026.md) | 2026 | tJ | variational, extrapolated | yes for tJ/square_64_O_h8_J0.4 (open 8x8, 8 holes, J=0.4, t'=0, with the -n n/4 term; the paper gives totals in units of t) | part |
| [Uniform-Charge-Density d-Wave Superconductivity in the Pure t-J Model at 1/8 Doping on an Infinite Cylinder](papers/yu-zhu-vumps-2026.md) | 2026 | tJ | none | no: infinite length, and the paper prints no ground-state energy, only energy changes with a twist | part |
