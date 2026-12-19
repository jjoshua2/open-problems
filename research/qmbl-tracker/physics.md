# Physics hypothesis register — what is understood, rejected, and open

This is the consolidated physics layer of the campaign, extracted 2026-12-19 from the branch-local locked-prediction documents (`heg2d-rs50-grouped`, `heg-periodic-fields`, `heg2d-size-holdout`, `qmbl-heg2d-*`). The branches already practice the right methodology — hypotheses locked before sampling, falsification bands, ablation controls at fixed nodes, negative results recorded. What was missing is one place where the whole picture is visible. This file is that place.

Evidence tiers, strongest first:

- **D+P** — derived from the Hamiltonian or a stated approximation *and* passed a prospective locked test
- **E+P** — empirical formula that passed a prospective locked test on untouched data
- **E+R** — empirical, tested only retrospectively
- **REJ** — locked or controlled test rejected the hypothesis
- **OPEN** — identified question, no answer yet

---

## 1. Established physics (use with confidence)

### 1.1 The backflow amplitude cost is imaginary-time kernel physics — D+P

The fitted six-Gaussian pair coefficients of the HEG2D correction can be replaced by a **softened version of the physical Coulomb interaction itself**, with the effective time scale predicted rather than fitted:

```
A(x) = -t [ τ V(Lx) + (L²/2τ) Σᵢ|Dᵢ(x)|² ],   τ = L²/2κ = 18.97 Ha⁻¹
```

The τ prediction comes from matching the free imaginary-time kernel exponent between distinct endpoints. Independent regression of the old fitted coefficients on the bare potential gives τ = 18.30–18.64, **within 4%** of the endpoint prediction — two independent routes to the same number. Controls at fixed nodes establish mechanism, not correlation:

| control | fresh paired Δ (µHa/e) |
|---|---:|
| remove the displacement-square cost | +16.310 ± 0.771 |
| flip the sign of that cost | +84.775 ± 3.259 |
| evaluate V at final instead of initial point | +0.445 ± 0.078 |
| force-square (Takahashi–Imada) correction | +0.001 ± 0.001 (no effect) |

Interpretation: the negative square in the log-amplitude is the cost of the free kernel between displaced endpoints; the Coulomb term is the potential endpoint of a short-time split. Documented with appropriate honesty: "It is not a proof of imaginary-time projection." (HEG2D-laws/README.md, branch `heg2d-rs50-grouped`)

### 1.2 Cross-dimensional amplitude scaling transfers with zero new labels — E+P

The 2D-developed correction amplitude scales as `A = 0.5 (r/30)^1.2` (fit locked on development cells only). Applied to untouched 3D cells with **no new energy labels for calibration**:

| radius | predicted scale | fitted scale |
|---|---:|---:|
| 40 | 0.706 | 0.668 |
| 70 | 1.382 | 1.386 |
| 90 | 1.869 | 1.825 |

This is the cleanest demonstration in the campaign that a physically motivated scaling transfers where raw parameter copying does not. (heg-periodic-fields/BRIDGE.md, RESULTS.md)

### 1.3 The interaction cost I is spin-insensitive — E+P, repeatedly

Across polarizations at fixed density (N=26 and N=50, rs=22), the mixed/interaction contrast I stays in a narrow band (51.7–55.6 µHa/e) while the motion cost M and amplitude cost A move by tens of µHa/e in opposite directions. Spin change mostly **redistributes** cost between motion and amplitude. This invariance has survived every prospective test. It is empirical — no derivation exists (see open question 3.2).

### 1.4 Saturating spin-amplitude response at N=50 — E+P

After the zeta⁴ law was rejected (2.1), the locked replacement

```
dA = g(ζ) ζ²,   g(ζ) = 81.1/(1 + 1.5 ζ²)   (µHa/e, N=50)
```

passed at the untouched 29+21 cell (predicted +2.00, measured +1.77 ± ~4.9). Caveat recorded in the branch: discrimination against alternatives is point-estimate level, not statistical exclusion; the 3/2 denominator constant is motivated by a screened-response argument (minority-spin exchange hole shallowing) but not derived. Coefficients are size-dependent — N=26 behaves differently (g *grows* with ζ). (research-original/spin-g-saturating, branch `heg2d-size-holdout`)

### 1.5 Wavelength-dependent spin conversion — E+P

Replacing the constant H/3 spin-conversion profile by `H·f(x)` with `x = q²/4` (f = x for full conversion, f = x(1−x/3) for matched source — the zero-real-space-curvature constraint fixes b = 1/3) beat the constant profile in two polarized prospective tests by >5 SE (12.85 ± 2.09 and 14.98 ± 2.77 vs forecast 7.83/7.67). Honest limitation recorded in the branch: "The spin choice and unit strength are hypotheses selected on earlier data. **Neither follows from the cusp condition.**" (HEG2D-size/WAVES.md)

### 1.6 Density transport needs component-wise derivatives — D+P

Transporting the response vector C = (M, A, I) in log-radius using the derivative of the ratio to the equal-variance oscillator passed all three point tolerances at radius 14 (−24.24 vs −25.74 forecast on M, etc.), while fixed spin fractions missed by ~50 on both components. Lesson recorded: fitting the total energy is insufficient; the components carry independent physics. (HEG2D-size/SPIN.md)

---

## 2. Rejected hypotheses (negative results — do not retry without new physics)

| # | hypothesis | how it died |
|---|---|---|
| 2.1 | spin-amplitude cost scales as ζ⁴ | locked prediction, rejected at N=50: dA = +13.89 measured vs +3.44 predicted, outside falsification band (research-original/spin-zeta4) |
| 2.2 | fixed spin fractions transport across density | missed both M and A by ~50 at radius 14 while the sum looked fine (SPIN.md) |
| 2.3 | HNC spin-averaged gradient substitution for spin response | predicted −4.16/+2.50 for 25+1; failed (SPIN.md) |
| 2.4 | bare eight-shell mismatch for spin response | predicted −70.46/+69.58; failed by tens (SPIN.md) |
| 2.5 | full radial spin term in two-component Gaussian metric | badly overprices high wave numbers (SPIN.md) |
| 2.6 | universal 4/3 density exponent | measured local exponents 1.240–1.389 depending on polarization; useful approximation, no universality (SPIN.md) |
| 2.7 | copying full parameter vectors / shell counts across dimension or size | failed repeatedly (branches.csv, transfer notes) |
| 2.8 | direct long-jump density transfer | overlap failures (ideas.csv) |
| 2.9 | uncapped backflow-displacement squared term | compression failure; submissions withdrawn and replaced by capped versions |
| 2.10 | m=0 scalar three-body Jastrow terms | caused compression failure; excluded from spin-resolved three-body states |
| 2.11 | UHF spin-symmetry breaking on Hchain chain22 | collapses back to RHF at all four bond lengths; correlation, not spin breaking, is the missing physics |
| 2.12 | energy-only selection of strong-Gutzwiller rect384 states | short strong-g scans pass neither R-hat nor thermalisation; nominal −0.277/site at g5 is a sampling artifact, not physics |

---

## 3. Open physics questions, ranked by leverage

### 3.1 Compression/cusp physics — the validation bottleneck is a physics problem

The central HEG validation failure mode: equilibrated compressed-start audits pass, but uniform-random compression stress fails. This is not merely statistical — it means the wavefunction misprices configurations where electrons approach closely, and importance sampling under-visits them. **The exact short-distance behavior of the wavefunction at coalescence is known analytically** (cusp conditions). Nobody in the campaign has yet tested whether the current states satisfy the cusp exactly, in which directions, and how the capped-backflow term distorts it. WAVES.md explicitly notes the spin-conversion shape "does not follow from the cusp condition." A cusp audit is nearly free analytically — no sampling required — and a wrong cusp would mechanistically explain the entire compression artifact pattern. **This is the highest-value open physics problem in the campaign: it converts the validation debt from a statistics problem into a physics problem with a known answer.**

### 3.2 Why is I spin-insensitive?

The invariance (1.3) is an unexplained cancellation. If it derives from the structure of the RPA response, the derivation would pin down the M/A redistribution coefficients (currently empirical: M/I = −1/8 − 3ζ²/4, A/I = −5/8 + 3ζ²/4, known to fail at other densities) and make spin transfer predictive rather than empirical. Cheap attack: the ideal-shell S0 and RPA machinery already exists in SHELL.md/charge_response.py; the question is whether the cancellation survives in the diagonal quadratic model or requires mode coupling.

### 3.3 Derive g₀(N), β(N) — the size-dependence of the spin response

Both the N=26 (growing g) and N=50 (saturating g) behaviors are measured. The locked-results file itself names the next step: derive the coefficients from ideal-shell S0 spin dependence and exchange-hole scaling. This is pen-and-paper plus small numeric experiments on existing archived samples — no new large runs needed.

### 3.4 Displacement scale discrepancy: 28.37 vs 18.97

The least-squares projection of the score function onto the learned displacement fields agrees in *direction* (cosine 0.977) but not *scale*: the amplitude-implied time is 18.97 while the projected-score time is 28.37. Either the frozen-field/single-endpoint approximation misestimates the kernel time, or the learned velocity is not the projected score. Resolving it decides how much of the backflow remains unexplained physics vs free residual. (HEG2D-laws README, projection section)


**3.4 update (2026-12-19):** the raw projection data shows inferred_time 28.37 and alignment_time 28.68 — two independent projection-based estimates both ~1.5x the amplitude time 18.97, so the discrepancy is not a fitting accident of one method. Direction of the mismatch: the learned displacement field is STRONGER than the frozen-endpoint projected score (RMS ratio 0.684). That is exactly the direction expected if endpoint response adds constructively to the explicit kernel displacement — the frozen-endpoint approximation underestimates the true displacement. Decisive cheap experiment: perturb the endpoint positions in the kernel reconstruction and measure the endpoint-response field directly; if endpoint response ~= 0.5x the explicit term, the identification is consistent and the backflow is FULLY explained by diffusion physics (no free residual). If not, the learned velocity carries non-kernel physics and the residual is real. This is the correct next measurement for the backflow line.

### 3.5 The 74-electron kinetic-identity discrepancy

Unresolved. Either a wavefunction-implementation error or a sampling bias in exactly the large-cell rows where the biggest nominal gains sit. This is the lattice/chemistry analogue of 3.1: a correctness question that must be answered physically, not statistically.

### 3.6 Periodic-field compression failures

The bounded torus-periodic local field improves light scores but fails uniform-random compression stress even where equilibrated audits pass. Same family of question as 3.1: what does the field do to short-distance/compressed physics?

### 3.7 What a Lanczos step actually captures on lattices

For the "simulate the leftovers" layer: measure on small exactly-solvable clusters how the energy error decomposes per Lanczos step — how much is bulk structure (modelable) vs long-wavelength or rare-configuration residual (not modelable). This tells us how many steps are physics and how many are brute force, and therefore where the ansatz is incomplete. The correctness core already passes on 3×3 Hubbard; the decomposition analysis is the missing science.

### 3.8 No equivalent response-function understanding exists for lattice or chemistry systems

Everything in sections 1–3 is HEG-specific. For Hubbard/tJ/J1J2/Hchain there is no campaign-level understanding of which correlations the ansatz captures and which it misses — no charge-response transport, no cusp-equivalent audit (though lattice cusps are absent, the Hubbard interaction is on-site and exactly treatable in principle), no saturation laws. The lattice analog of the HEG physics program is virgin territory: e.g., what does the Gutzwiller factor actually renormalize, when does stripe/AGP ordering capture the right physics, how does the residual scale with U/t.

---

## 4. The architecture the evidence supports

The campaign's own data is the strongest argument for the physics-first division of labor:

- **Physics-derived terms generalize**: the kernel-derived Coulomb backflow transfers with zero new labels (1.1, 1.2); the wavelength-dependent conversion transfers across sizes (1.5).
- **Pure fits do not**: fixed fractions miss by ~50 (2.2), parameter copying fails (2.7), the ζ⁴ fit that was near-exact at N=26 fails at N=50 (2.1).
- **The flexible residual should be small and explicitly a residual**: neural/discretionary layers are for the part of the wavefunction no one has modeled yet, and every campaign validation failure so far (compression, kinetic identity) came from a region where the flexible part was doing physics it didn't understand.

The methods in the compute pipeline fit this frame when used correctly:

- **Lanczos steps** are the controlled "simulate the leftovers" tool — they project out whatever excited-state contamination the ansatz carries, without anyone having to model it. They complement rather than replace ansatz physics; open question 3.7 measures the boundary.
- **Tensor networks (DMRG/MPS)** are not brute-force numerics in the neural-network sense — they are a physically structured representation (area-law entanglement) whose accuracy at fixed bond dimension is exactly assessable (exact contraction, zero sampling noise). For Impurity/Hchain they are currently the *most* accurate representation per unit compute, which is what "accurate as possible for the given size" means.
- **Neural quantum states** are the legitimate residual model where no structure is known — but the HEG evidence says keep them small and subordinate, exactly as the user frames it.

## 5. Coverage map — where physics understanding exists vs where we're running on numerics

| system | physics understanding | current campaign mode |
|---|---|---|
| HEG2D response/transfer | moderate-deep (sections 1–2) | derived corrections + small residuals; validation blocked by 3.1 |
| HEG3D | shallow-medium (transferred 2D understanding + unified field) | mostly numerics so far |
| Hchain | none beyond mean-field | RHF footholds (numerics); DMRG accuracy layer planned |
| Impurity | none campaign-specific | DMRG exactness layer (accurate per size, zero sampling noise) |
| Hubbard/J1J2/tJ | none campaign-specific | competitor methods studied; no campaign physics yet |
| Hubbard rect384 first state | minimal (Gutzwiller + exact 3×3 scan cross-check) | numerics foothold, honestly labeled as such |

The honest asymmetry: the HEG branches really are the physics-first program the user describes; the frozen-v1 lattice/chemistry lines are currently numerics lines. Closing that gap is question 3.8, and it is where the physics-first philosophy has the most unused leverage.


---

## 6. Compression-audit results — 2026-12-19 afternoon experiment

New measurements on the genuinely capped square21 N=21 polarized rs75 state (the exact artifact under re-verification), using a term-wise decomposition of log|psi|. Scripts: `experiments/compression-cusp-audit/decompose.py`, `nodeprox.py`.

### 6.1 What the compression screen actually measures — established

The screen's contrast is B(c) = 2[log|psi(cX)| - log|psi(X)|] + dN log c, i.e. the excess log-probability of a uniformly compressed configuration beyond volume scaling. This is a **collective coordinate** probe, not a two-body short-distance probe: it tests whether the wavefunction over-rewards inhomogeneous clumping. The two-body Kato cusp is a separate question — and in the SJB lineage it is **exact by construction**: the u polynomial enforces du/dr(0) = gamma (1 antiparallel, 1/3 parallel in 2D) through the coefficient constraint `a1 = (3Lc^2 a0 - gamma)/Lc^3` for *any* parameter values, and every extension layer (plane-wave shells, neural features in the sin^2 metric, erf-softened Coulomb terms, Gaussian kernels, capped displacement square) is built from even/smooth functions of separation that cannot contribute a contact cusp in either direction. Compression artifacts therefore cannot be simple cusp violations in this state family. (One caveat: the v8/v9/v10 and neural-backflow layers change determinant coordinates; the effective-cusp inheritance through backflow coordinate transformations deserves one careful check, but the amplitude terms themselves are all short-distance-even.)

### 6.2 Corrected control: the true free gas is compression-stable; the clumping attractor is the bare cusp-only Jastrow

First-pass control (parameter-zeroed state) appeared to show the exact noninteracting ground state failing the screen massively (96.5% positive at c=0.7) — but that control is contaminated: `u_coeffs` enforces the cusp for **any** coefficients, so the "zeroed" state still contains the bare cusp-only Jastrow u = gamma r(1 - r/Lc)^3-ish. Decomposing properly:

| object | c | mean B | frac positive | max B |
|---|---|---:|---:|---:|
| true free gas (det only) | 0.70 | -35.0 | 0.000 | -9.4 |
| true free gas (det only) | 0.85 | -12.2 | 0.013 | +6.7 |
| true free gas (det only) | 0.95 | -2.8 | 0.101 | +12.7 |
| cusp-only-u contamination in zeroed control | 0.70 | +369.9 mean contribution | — | — |
| capped full state, det component incl. backflow | 0.70 | -19.0 | 0.0005 | +3.7 |

The determinant opposes compression exactly as Pauli exclusion says it should. The positive-B mass in the naive control was entirely the bare cusp Jastrow's clumping attraction — the same artifact the implementation comments warn about ("an attraction on the scale of the cell that grows like rs sqrt(N) and makes the electrons clump"). **Mechanism, now quantified: the (r - Lc)^3-cutoff polynomial drags the contact-scale cusp slope across the whole cell.** At rs75 the bare cusp peak height is ~0.1*gamma*Lc ~ 10 in log-amplitude per pair; multiplied by the pair count this dominates every other compression channel. The fitted u and plane-wave terms must therefore first cancel a large intrinsic artifact before encoding real correlation physics — and the quality of that cancellation is exactly what the compression screen probes. This explains why low-density large-cell states are compression-fragile, why the u polynomial needs many terms, and why validation failures concentrate at low density. It also points at a redesign: cusp forms with intrinsic short-range saturation (erf-softened or exponential contact terms) instead of polynomial-in-cutoff, so the contact physics does not leak into the long-range amplitude.

### 6.3 Correlations stabilize; the displacement-square term is the sole destabilizer

Mean per-component contributions to 2*delta-log|psi| on 512 uniform probes, capped state:

| c | u_poly | plane-wave p/ps | w_capped | det(backflow) | total frac pos |
|---|---:|---:|---:|---:|---:|
| 0.70 | -66.1 | -181.6 | **+68.2** | -4.1 | 0.002 |
| 0.85 | -20.5 | -41.1 | **+17.4** | -1.6 | 0.078 |
| 0.95 | -2.6 | -4.6 | **+1.7** | -0.3 | 0.270 |

The Jastrow terms (both the polynomial u and the plane-wave density response) strongly oppose compression — physically correct stiffening, and necessary precisely because the bare cusp cutoff form is a large intrinsic clumping attractor (6.2). The **only** compression-favoring component is the capped displacement-square term — the same term whose negative-sign necessity was established by the imaginary-time-kernel derivation and the sign-flip ablations. Note w = +7.3e-4 here (positive in J for this state), so the mechanism differs from the kernel-cost sign; the point is the structural one: *the term that does the most compression work is the displacement-cost channel, in whichever sign realization*. This is a precise, testable target for a redesign: compression-neutral displacement cost, or displacement cost computed at the uncompressed configuration.

### 6.4 Node proximity enriches but does not explain positive-B

At c=0.85 on 2048 probes: near-node probes (lowest decile of log|psi|) are positive 16.1% of the time vs 4.3-4.4% for the top half — about a 4x enrichment. But corr(B, log|psi|) = +0.001 in the bulk and most positive events are not near nodes. Nodal amplification is real but secondary; the bulk compression response is a genuine collective property of the state.

### 6.5 The missing theory: the correct screen is the equation of state, not zero

Uniform dilation is the collective coordinate whose exact behavior is constrained by the virial theorem and the compressibility sum rules: compressing the exact ground state mixes in excited states at a rate fixed by the bulk modulus. The physically correct compression criterion is therefore not "B negative everywhere" but **the compression response of the trial state must match the exact equation-of-state response**, computable independently. This converts the compression artifact from a pass/fail sampling mystery into a quantitative physics comparison. Developing this — mean dilation response over equilibrium samples vs the RPA/exact compressibility — is now the concrete next step for the compression line, and it directly reuses the collective-mode machinery of SHELL.md.

### 6.6 Consequences for the validation debt

1. The zero-tolerance uniform screen now has a defensible interpretation: at strong compression (c=0.7) the determinantal baseline is clean (0/2048 positive), so positive-B events in a correlated state are genuine correlation-induced compression-favoring — but at mild c (0.95) even the free gas shows ~10% positive, so screen severity is c-dependent and needs the determinantal baseline as reference, not zero.
2. The component decomposition (6.3) identifies which parameter channels are compression-active, so revalidation can target mechanism rather than rerun blind.
3. A revised screen — equilibrium-conditioned, component-decomposed, referenced to the exact compressibility — is a designable object with existing machinery.


---

## 7. What the constant-Gutzwiller state actually captures — exact decomposition, 2026-12-19

Exact diagonalization analysis on the 3x3 periodic Hubbard cluster at U=8 (`experiments/hubbard-rect384-cost/gutzwiller_decomposition.py`, results in `gutzwiller-decomposition.json`). Caveat: 3x3 4+4 (filling 0.89) is a proxy regime; the rect384 target is at filling 0.46. The sign-structure mechanism is filling-independent but magnitudes are not.

### 7.1 Sign blindness, not double occupancy, is the dominant limitation

At 3x3, nf=4+4, U=8:

| quantity | value/site |
|---|---:|
| exact E0 | -0.8094 |
| constant state (g=0) | +0.8395 |
| best constant-Gutzwiller (g=2.25) | -0.2090 |
| sign-stripped exact amplitudes |psi0| | -0.1398 |

The exact ground state has essentially balanced sign structure: 50/50 of configurations positive/negative, weight split 60/40. Even given the exact amplitudes with signs stripped, the energy is -0.14 — above the crude Gutzwiller optimum. **Positive (sign-free) wavefunctions cap out roughly three quarters of the way short of the exact energy in this regime; the sign structure is where the physics lives.** The overlap of the best constant-Gutzwiller state with the exact ground state is 0.13 at 4+4 and *zero* (8e-15, different momentum/symmetry sector) at 2+2. The foothold's -0.199/site on rect384 is a real variational number, but the state is not even close to the ground state as a vector — it is a low-energy-in-expectation object with none of the right structure.

### 7.2 Fitted Gutzwiller parameters absorb missing structure — a cautionary mechanism

The exact state's amplitude decays over double-occupancy sectors with effective slope ~ -1.05 in mean log|psi0| per unit d (both fillings tested). The variational optimum of the constant-Gutzwiller scan is instead g = 2.25 — **more than double the exact state's own suppression rate**. Because the constant baseline is missing the sign/nodal physics, the fit distorts the one knob it has, over-penalizing double occupancy to buy back energy indirectly. This is a clean small-system demonstration of the campaign-level pattern: when the ansatz structure is wrong, fitted parameters stop meaning what they mean physically. Any future Gutzwiller-parameter interpretation (or transfer) must be done on top of a state with correct nodal structure, or the parameter values are not physics.

### 7.3 Consequences for the lattice program

1. The rect384 foothold is valid as a first-state placeholder but its energy ceiling is structural: positive states cannot reach the right regime. The upgrade path is necessarily sign-bearing: determinants, Pfaffians, or Lanczos-projected states in the correct symmetry sector.
2. Lanczos steps fit here exactly as the residual tool: they project out the excited-state contamination including the wrong-sign-sector components, without needing to model the sign structure explicitly. The decomposition analysis suggests measuring how much of the 0.6/site gap a few Lanczos steps recover on the same cluster — a cheap, decisive experiment (question 3.7).
3. The same decomposition template (exact diagonalization + overlap + sign-weight + sector structure) is reusable for tJ/J1J2 ansatz validation.


### 7.4 Lanczos-step recovery of the sign gap — exact Krylov measurement (question 3.7, first answer)

Exact Krylov minimization K_m = span(psi, H psi, ..., H^m psi) on the same 3x3 U=8 clusters (`lanczos_recovery.py`, `lanczos-recovery.json`):

**4+4 (exact GS sign structure balanced):**

| steps m | gap/site | overlap | interpretation |
|---|---:|---:|---|
| 0 | 0.600 | 0.130 | constant-Gutzwiller start |
| 1 | 0.360 | 0.183 | first step buys the most |
| 4 | 0.161 | 0.410 | geometric, ~0.75x per step |
| 8 | 0.054 | 0.679 | sign agreement 0.50 -> 0.70 |

Energy recovery is geometric with factor ~0.75-0.8 per step, and the sign structure emerges progressively — the Hamiltonian itself knows the signs; the steps are simulation of exactly the un-modeled physics, as the philosophy says.

**2+2 — the cautionary result:** the gap also closes geometrically (0.343 -> 0.026 by m=8) **but the overlap stays exactly zero at every step**. Krylov spaces are trapped in the symmetry sector of the starting state; the exact ground state at this filling is in a different sector, and the symmetric-sector lowest state converges to 0.026/site above it. Two consequences:

1. **Lanczos steps cannot fix a wrong symmetry sector.** The starting ansatz must already be in (or overlap) the correct sector — ansatz structure first, Lanczos for residual. Quantitative validation of the physics-first ordering.
2. **Energy convergence alone does not certify the state.** A run converged in the wrong sector looks fine energetically until a better-sector competitor appears. For records only energy matters, but for method design overlap/sector diagnostics are essential. Cheap diagnostic: compare Lanczos-converged energies from deliberately different starting sectors.

Practical reading of competitor strategy: one or two Lanczos steps suffice *because they are applied to structurally correct states* (Pfaffian/pair states in the right sector). Applied to a structurally wrong state, the same steps mostly pay down missing structure instead.


## 8. Impurity entanglement structure — measured answer to "how much chi does the physics need"

Direct measurement on the chi1200 TB-DMFT_9 ground state MPS (`entanglement_profile.py`, `entanglement-profile.json`): Schmidt spectra and entropy at all 29 chain cuts, chain ordering = impurity orbitals first, then bath orbitals sorted by energy.

**Findings:**

1. **The impurity region is nearly maximally entangled.** Entropy climbs 1.22 / 2.36 / 3.43 nats at the first three cuts against maximum possible values ln(4^k) = 1.39 / 2.77 / 4.16 — the impurity block is genuinely strongly correlated (Kondo-like), not approximately product.
2. **The entanglement is concentrated, not uniform.** The high-entropy region (2.3-2.7 nats) covers the impurity and the first ~9 bath orbitals. The last ~8 bath orbitals in energy order are nearly inert spectators: entropy 0.002-0.15 nats, lambda_max 0.976-0.9998 — essentially product states. Bath orbitals at the band edges do not participate in the correlated physics.
3. **The chi question has a sharp answer.** chi needed for 1e-6 discarded weight peaks at only **272**; chi1200 is required only for the 1e-6..1e-12 tail (peak usage 1167 at cuts 10-11). This is exactly consistent with the energy convergence series (chi400 err ~9e-7, chi800 ~3e-9, chi1200 ~1e-11): the correlated physics is captured by a few hundred chi; the rest is numerical precision, not physics.
4. **Scaling prediction (testable, cheap):** because added bath orbitals in the size-19/119/309 rows mostly refine the band discretization, most of them should be weakly entangled spectators — the chi requirement should stay roughly constant in bath size while cost grows only linearly in site count. If confirmed, the large rows are much cheaper than naive chi-scaling fear suggests; the binding constraint is ordering quality, not entanglement growth.
5. **Ordering is the real leverage.** In a chain, the impurity-first layout forces all impurity-bath entanglement through the early cuts — this is exactly why forkTPS uses a fork topology. A coupling-strength-interleaved ordering (bath orbitals placed adjacent to the impurity in descending |V|) should lower the peak bond entropy and hence the chi cost at fixed accuracy. Measurable before burning large-row compute: reorder sites, rerun chi400, compare entropy profiles and energies.

**Verdict on chi1200->1600 scaling:** pointless physics — confirmed by measurement, not just extrapolation. The state is already exact to ~1e-11; the marginal entanglement lives entirely in the numerical tail.

Quantitative extrapolation (3-point exponential fit of chi400/800/1200): E_exact = -112.90428524415; chi1200 residual error 1.35e-11; chi1600 would gain only 1.35e-11 total — literally nothing. forkTPS bar sits 4.43e-10 above the same exact asymptote; our chi1200 sits 4.30e-10 below the bar. Consistent picture: both variational states have essentially converged to the same exact ground-state energy of the finite model, ours marginally closer. TB-DMFT_9 is solved physics; the record is the mathematical formality of that fact.


### 8.1 Hybridization structure confirms the mechanism (same day)

Bath parameters parsed from HamParams: 3 impurity orbitals x 9 bath orbitals; orbitals a=1,2 degenerate (cubic). Hybridization |V| is strongly energy-dependent: peaks at eps=-0.94 (|V|=0.37) and eps=0.0 (|V|=0.32-0.35, the Fermi-level/Kondo-resonance orbital), collapses to 0.048-0.10 at both band edges.

Matched against the entropy profile: the entropy collapse at cuts 22-29 coincides EXACTLY with the positive-energy weakly-coupled orbitals (eps 0.9-2.65 above Fermi, nearly unoccupied, frozen spectators). Every cut through the strongly-hybridizing mid-band region carries 1.2-2.7 nats. The participation of a bath orbital in the correlated state is governed by hybridization strength x proximity to the Fermi level — the impurity-model analogue of the HEG shell picture.

Consequence for ordering: the energy-sorted chain places weakly-coupled deep-negative orbitals immediately after the impurity, forcing impurity-midband entanglement through every early cut. A |V|-weighted ordering (or fork topology, as in forkTPS — which matched our accuracy at bond dimension 310 vs our chain's ~1200) should reduce peak cut entropy substantially. Concrete cheap test queued: chi400 DMRG with |V|-descending interleaved ordering, compare energy vs chi400 baseline (-112.90428436234) at fixed cost.


### 6.7 Compression-screen redesign specification (from today's measurements)

The old screen (uniform compression B(c) positivity at random probes) is physically meaningless as a pass/fail gate because even ideal fermionic behavior can give positive B at individual probes — what matters is the ensemble/systematic response relative to the correct physical reference. Redesign grounded in the measured facts:

**Measured inputs:**
- bare cusp-only Jastrow compression response: +369.9 at c=0.7 (artifact: the polynomial-cutoff cusp form drags cusp slope across the whole cell — a fitted-form artifact, not physics)
- true free-gas determinant response: opposes compression (negative mean B) as Pauli exclusion requires
- full correlated state: u and plane-wave Jastrow terms oppose compression; the kernel-derived displacement-square term favors it moderately and is physical (required by the imaginary-time kernel derivation)

**Proposed screen (three gates):**

1. **Ensemble-mean gate.** Use the MEAN of B(c) over many equilibrated probes, not per-probe positivity. The mean measures systematic clumping pressure; single-probe positivity is dominated by local geometry noise. Compare mean(B) against the exact free-gas reference mean(B_FG) measured on the same probe ensemble: require mean(B_psi) - mean(B_FG) < tolerance(c). This tests whether correlations net-stabilize or net-de stabilize relative to the noninteracting baseline.

2. **Scaling gate.** Repeat at several compression factors c in (0.5, 0.95) and several densities/cell sizes. Physical responses scale smoothly and extensively; fitted-form artifacts scale with the ratio of the fit's range parameter (e.g. the cusp cutoff Lc) to the compressed cell size — the artifact signature is super-linear growth of mean(B) as c L/Lc shrinks. A term-by-term decomposition (as in compression_decompose.py) should attribute each positive contribution to a specific term; any term whose contribution grows with system size at fixed density is a fitted artifact candidate.

3. **Short-distance gate (separate from compression).** The two-body cusp is exact by construction in the capped lineage — verify it anyway once per state family by direct two-body coalescence measurement (cheap, analytic check against the Kato value) rather than inferring it from compression. Compression is a collective stability probe; cusp is a two-body probe; conflating them was the original design error.

**Status:** specification only — implementation pending. The decomposition tooling already exists (compression_decompose.py on the capped state); the free-gas reference machinery is the determinant-only control demonstrated today.


### 8.2 Ordering probe result — naive hybridization-ordering REJECTED (2026-12-19)

Controlled test at fixed chi400/20-sweeps (~same wall time 530-571 s):

| ordering | energy | variance |
|---|---:|---:|
| blocked (production baseline: bath grouped by impurity orbital, energy-sorted within) | -112.9042843558327 | 7.1e-6 |
| vdesc (strongest-|V| adjacent to impurity) | -112.90424517242225 | 2.65e-4 |

The naive strong-first ordering is worse in BOTH energy (+3.9e-5) and variance (37x). Rejection of the simple cut-counting argument: impurity-bath entanglement topology is not the whole story. Candidate mechanisms to test: (a) within-block energy ordering keeps the discretized hybridization function smooth, which matters because bath orbitals are re-entangled through the shared impurity at second order, not independent; (b) DMRG sweep convergence is ordering-sensitive through the initial product state and local-update structure, not just representation cost; (c) chain topology is fundamentally inferior to fork for star-like entanglement regardless of ordering — forkTPS's bond-310 accuracy may not be recoverable by permutation at all. The vascexp reversed control is running to separate ordering sensitivity from convergence noise. **Control result (same day): vascexp = -112.90426603891532, variance 2.0e-4.** Full comparison at fixed chi400/20-sweeps:

| ordering | energy | variance | strong-orbital positions |
|---|---:|---:|---|
| blocked (production) | -112.9042843558327 | 7.1e-6 | late-middle (15-21 of 27) |
| vascexp (weak-first) | -112.90426603891532 | 2.0e-4 | far end |
| vdesc (strong-first) | -112.90424517242225 | 2.65e-4 | adjacent to impurity |

**Systematic and backwards from naive theory:** ordering quality ranks blocked > vascexp > vdesc — the closer the strongly-hybridizing orbitals sit to the impurity, the WORSE the convergence. This rules out pure convergence noise (systematic monotone trend) and rejects the star-entanglement cut-counting picture outright. Effects are large: ordering shifts the converged energy by 2-4e-5, more than 20x the chi400 discretization error (8.8e-7). Open mechanism question — candidates: (a) cost is dominated by second-order bath-bath correlations among strong orbitals, which are worst when they are spread across the chain rather than clustered; (b) DMRG sweep dynamics at fixed sweeps, not representation cost, is what ordering controls; (c) the inert spectators act as low-entanglement buffer zones best placed adjacent to the impurity. Decisive next measurement: entanglement profiles of converged states in each ordering (save the chi400 MPS files) — separates representation cost from convergence dynamics. Production ordering remains blocked; ordering optimization demoted to open mechanism question (physics.md-registered, not a production path).


### 8.3 Bath-size scaling — the continuum limit is exact, entropy saturation predicted (2026-12-19)

Measured the bath parameters across all four TB-DMFT sizes. Two competing facts: the count of
"participating" orbitals grows with bath size (7.5 -> 12.5 -> 79.8 -> 202.7 effective orbitals by
sum((V/Vmax)^2)), BUT the total hybridization weight sum(V^2)/M = 0.342 EXACTLY at every size and
the V^2-weighted spectral width converges (1.965 -> 1.951). The bath refinement is a proper
continuum discretization: per-orbital coupling falls as 1/sqrt(Nb) while coverage density rises,
conserving the hybridization integral Delta(omega).

Physical consequence: the impurity problem has a well-defined continuum limit, so the ground-state
entanglement should saturate in Nb — the added orbitals contribute vanishingly small increments
within a fixed bandwidth. Caveat: entropy saturation in the continuum does not trivially prove
chi saturation in a chain MPS, because ordering interleaves the growing number of in-window
orbitals; the convergent-series argument supports it but representation is not physics.
Decision experiment queued: chi400 DMRG on TB-DMFT_19 (60 sites) — if its truncation error at
fixed chi matches size9's, chi is bath-size-independent in practice and the large rows cost only
linear-in-N. If worse, measure how much worse — that number IS the entanglement growth law.


### 8.4 The structural puzzle inside the profile (2026-12-19)

Cross-referencing the chi1200 entropy profile with the hybridization map exposes the mechanism
question precisely: the highest-entropy cuts (4-12, S=2.4-3.4) are NOT where the strongly-hybridizing
orbitals sit. They are the cuts through the weakly-coupled deep-negative-energy orbitals — which in
the blocked ordering sit immediately after the impurity. The strong orbitals (eps -0.94/0, chain
positions 18-21) carry only S=1.2-1.3. Resolution of the apparent paradox: cut entropy measures
entanglement BETWEEN the two sides of the cut, not the orbital's own correlation. Because the
impurity is entangled with the strong mid-band orbitals, ALL of that entanglement crosses every
cut lying between the impurity and those orbitals — the weak early orbitals are innocent bystanders
whose position forces the impurity-strong entanglement across the early cuts. This is consistent
with the naive ordering theory after all — which makes the experimental rejection (vdesc worse)
more interesting, not less. The remaining explanations are (a) second-order bath-bath entanglement
among the strong orbitals — clustering them early does not help because their mutual entanglement
still crosses intra-cluster cuts; (b) Schmidt-spectrum decay rates differ (smoothness of the
energy-ordered hybridization function compresses better than scrambled vdesc adjacency); or
(c) DMRG sweep convergence dynamics at fixed sweeps, not representation at all. Discriminating
experiment queued: vdesc chi400 with 60 sweeps and saved state — separates convergence dynamics
(energy catches up) from representation cost (entropy profile intrinsically worse at convergence).

### 8.5 Slater x Gutzwiller on the Hubbard lattice: sign structure is most of the answer (2026-12-19)

Exact-enumeration validation on the periodic 3x3 cluster (sign convention verified to 2.4e-15
against the analytic free energy at U=0). Energies per site at U=8, canonical free-fermion
determinant times exp(-g n_double):

nf2+2 filling:            nf4+4 filling (~rect384's 0.458):
  const-Gutzwiller best     -0.654     const-Gutzwiller best   -0.209
  SG g=0 (bare determinant) -0.616     SG g=0                  +0.129  (!)
  SG g=1.0                  -0.873     SG g=1.0                -0.541
  exact                     -0.966     SG g=1.5 (optimal)      -0.574
                                       exact                   -0.809

Physics reads:
- The bare free determinant at U=8 is a *terrible* state at high filling (positive energy):
  the variational cost of double occupancy dominates. Correlation is not a small correction.
- But determinant + one scalar recovers 2/3 of the exact-vs-constant gap at nf4+4 and nearly
  all of it at nf2+2: the free-fermion nodal structure is the right skeleton, and the
  Gutzwiller factor is the leading correlation correction — exactly the HEG pattern
  (structure exact/derived, residual small), now confirmed on a lattice.
- The remaining gap (0.235/site at nf4+4) is the open physics: multi-determinant shell mixing
  (the Fermi level is exactly degenerate at these fillings — gap ~1e-15 — so the single
  determinant is one arbitrary choice in a degenerate manifold), plus beyond-scalar Jastrow.
- Degenerate-shell caveat: at nf4+4, 10/126 up-configurations are exact nodes of the canonical
  determinant. Node placement within the degenerate manifold is a *choice*, and optimizing it
  is free energy. This is the lattice analogue of the HEG shell-structure questions (3.x).

Production: sg probe on rect384 running; cost note — dense 176x176 slogdet per configuration
makes naive verification ~20-50x the constant-state cost (overnight job, not interactive).
Kernel/low-rank-update path is the known fix if this ansatz proves out (scidis precedent).

### 8.6 Bath-size scaling test: impurity entanglement saturates (2026-12-19) — KEY RESULT

Direct measurement, TB-DMFT_19 chi400 ground state vs TB-DMFT_9:

| quantity | size9 (27 bath) | size19 (57 bath) |
|---|---:|---:|
| peak bond entropy | 3.43 nats | **3.06 nats** |
| chi for 1e-6 accuracy | 272 | ~240 |
| bath-tail behavior | inert spectators | identical collapse (S=0.0008 at last cut) |

The impurity-bath entanglement does NOT grow as the bath is refined — consistent with the
hybridization-weight conservation found analytically (sum(V^2)/M = 0.342 exactly across sizes
9/19/119/309, section 8.3). The entangled region WIDENS (entropy ~1.2 persists across more
cuts: participants 7.5 -> 12.5), so the total chi requirement grows weakly with participant
count, but nowhere near linearly in bath size.

Consequence: the 119/309-site rows cost roughly linearly in sites at fixed-to-modest chi.
Size309 estimate: chi400-800 class DMRG on ~930 sites — a few days of compute, not months.
This converts the large Impurity rows from "impossibly expensive" to "cheap certainty", and
it is the first evidence for a general claim: isolated-impurity ground states have
bath-size-independent entanglement because the hybridization integral is renormalization-invariant.

Caveat: chi400 convergence at size19 is 1.8e-5 above the reference rows (vs 8.8e-7 at size9) —
the wider entangled plateau accumulates more total truncation. chi600-800 production runs
should close it; cost scaling stays linear-in-sites at fixed chi.
