# Unconditional finite 3D electron-gas lower bounds: 79 ZPF fallback rows

These are **fallback coverage**, not new variational states, record gains, dilute-crystal zero-point estimates, or proof of phase ordering. The affected inventory found 79 finite 3D QMBL IDs with no remaining unconditional registered floor after marking affected ZPF/density-concavity rows conditional. `conditional_inventory.csv` preserves the complete input inventory and old conditional comparators. All 79 official raw source files were obtained by the independent auditor; each Git blob is checked against both the pinned source and the current source SHA. Source pin: `quantum-many-body-leaderboard/quantum-many-body-leaderboard@8f93cdc52874c5da118c520485f6ce9b5d2eda16`. All these entries are exactly PBC, Gamma twist, SC/FCC/BCC, with their actual two spin counts, electron count and density from JSON. No extrapolations, floating relative error models, or external numerical assumptions enter these bounds. `QMBL_RULES.md` §12.1–12.2 specifies finite cell volume, twist, Ewald self and background, total-Hartree storage.

## Uniform-ball electrostatic inequality

This is the existing shape-independent periodic Coulomb-smearing proof (previously independently reproduced in the 36-electron rectangular finite proof; see `qmbl_heg_rect36/README.md` and predecessor `qmbl_ueg_overlap_finite/frozen/README.md`, elementary comparison). We derive it explicitly here.

Let η_R be the probability density uniform in the three-dimensional ball radius R; let ρ=η_R*η_R. It is spherical, supported within 2R, unit mass. Its Coulomb deficit d(x)=1/|x|−(ρ*1/|·|)(x) is nonnegative by Newton's theorem: each spherical shell of radius t has potential 1/max(|x|,t). Thus d vanishes outside 2R. For one shell the spatial integral of the deficit is 4π∫_0^t (r−r²/t)dr=(2π/3)t². Since the second moment of ρ is twice the second moment 3R²/5 of η_R, the integral D of d is 4πR²/5. The regular part of d at zero is −6/(5R): the uniform-ball potential inside is 3/(2R)−r²/(2R³), whose mean against η_R is 6/(5R).

Let Λ be the actual primitive period lattice with volume V and G its zero-mean Coulomb Ewald periodic Green function, G(r)=1/|r|+ξ+o(1) near the origin. Then

G(r)−(G*ρ)(r)=Σ_{a∈Λ} d(r+a)−D/V.

Indeed both sides have zero mean and distributional Laplacian −Δ=4π(δ_per−ρ_per), so they agree. There is no separate approximated Madelung constant. The smeared energy ½ Σ_{i,j}(G*ρ)(r_i−r_j) is nonnegative: its nonzero reciprocal coefficients are 4π |η̂_R(q)|²/(V |q|²)≥0, and the density factor is a modulus square. The omitted point-pair deficits are nonnegative, as are all nonzero self-image deficits. The self term contributes −N·6/(10R), and the mean subtraction across all point pairs and all self terms contributes −N²D/(2V). Therefore, for the exact finite Ewald convention E_pot=Σ_{i<j}G(r_i−r_j)+Nξ/2,

E_pot/N ≥ −3/(5R)−2π(N/V)R²/5.

The inequality holds at every distinct-particle configuration (coincidences treated as a quadratic-form limit); no assumption about nonoverlapping balls, lattice sites or harmonic fluctuations. Put R=rs and V=N·4πrs³/3 to obtain −9/(10rs) exactly. It applies to any of the tested cell shapes.

## Exact kinetic minimum, cell conventions, and units

Primitive real vectors use conventional cubic length A. In units A/2, columns/rows may be chosen SC: (2,0,0),(0,2,0),(0,0,2); FCC: (0,1,1),(1,0,1),(1,1,0); BCC: (−1,1,1),(1,−1,1),(1,1,−1). Primitive volumes A³/m have m=1,4,2 respectively. Reciprocals q=(2π/A)(h,k,l) satisfy integer primitive-vector pairing; equivalently all integer triples (SC), all three same parity (FCC), or even sum (BCC). The actual simulation cell has V=N·4πrs³/3, A³=mV, not a conventional cubic box of volume V for non-SC lattices. All Γ twist. Each spin sector fills its own lowest kinetic eigenvalues, one electron per reciprocal momentum, so the free kinetic minimum is 2π²(S_up+S_dn)/A² with S_σ exact summed squared integer norms. Neither spin sector is inferred from the crystal polarization or from a state label.

Writing C=2π²/(A/rs)²=[(9/2)π⁴/(mN)²]^(1/3), use explicit rational lower π and rational cubic bisection to get C_lo ≤ C. Integer shell enumeration includes every smaller or degenerate occupied mode. Then

E_ground/N ≥ (S_up+S_dn) C_lo/(N rs²)−9/(10rs).

`lower_physical` is this exact rational Hartree/electron lower endpoint; `lower_total=N*lower_physical` is the exact rational stored total-Hartree endpoint. No rounded float is used for the certificate. The printed decimal logs are summaries only. The source `conditional_retired_total` is a trace of the superseded conditional row, not an asserted upper or a gain target, and the two proof categories must not be merged.

## Reproduction

Run `python certify.py` then `python replay.py` with Python standard library. Generator uses a complete parity-filtered signed integer cube and rational Machin/cube bisection; independent replay derives reciprocal admissibility from the primitive matrices and determinants, counts shells by sorted absolute triples, independent signed permutations, and verifies each exact rational endpoint and source SHA. All 79 pass both. No archived external code is needed. `SHA256SUMS` validates the included files. The exact spin-count spectra are per source geometry and no historic conditional numerical value is needed by the inequality. Source JSON is redistributed under unchanged `QMBL_LICENSE`.
