# Exact finite Hubbard charge–boundary response from eight independently certified energy intervals

**Retrospective physical certificate, not a new numerical experiment.** At fixed half filling, raising onsite interaction from U/t=2 to 8 in the literal 4×4 cell suppresses its finite periodic-versus-π-twisted energy difference by at least **91.89%** and raises the probability that a uniformly selected site is singly occupied by at least **13.26 percentage points**, even when comparing different tested boundary signs at either endpoint. This gives a quantitative link between suppression of local charge fluctuations and reduced finite boundary sensitivity; it is not a bulk Mott-transition or conductivity proof.

## Matched inputs

Literal Hubbard/square_16_{P,PA}_8_{2,4,6,8}, 16 sites, fixed N_up=N_down=8, t=1, unshifted onsite U n_up n_down, total energies in t. P all 32 nearest-neighbor hopping terms −t, PA periodic in x and antiperiodic in y (one seam-direction sign change), same graph/magnitude/interactions. These are *different* boundary Hamiltonians, not derivatives of a continuous twist. The eight existing independently checked energy enclosures are width 10^-7 t; no altered original gates or inferred exact real equality.

| U/t | P exact total ground-energy interval (t) | PA exact total interval (t) | Δ=E_P−E_PA (t) |
|---:|---|---|---|
| 2 | [−18.017571824200, −18.017571724200] | [−20.112711534276, −20.112711434276] | [2.095139610076, 2.095139810076] |
| 4 | [−13.621854921162, −13.621854821162] | [−14.593499020956, −14.593498920956] | [0.971643999794, 0.971644199794] |
| 6 | [−10.552218091567, −10.552217991567] | [−10.912368181034, −10.912368081034] | [0.360149989467, 0.360150189467] |
| 8 | [−8.468875114196, −8.468875014196] | [−8.638711154401, −8.638711054401] | [0.169835940205, 0.169836140205] |

Strictly positive twist difference at all four points, strictly decreases between successive sampled couplings, Δ(8)/Δ(2) ≤0.0810619680847136 (display approximation; exact fraction in ROWS.log), reduction ≥91.893803%; Δ(2)/Δ(8)>12.33. No claim of monotonicity between sampled couplings or thermodynamic stiffness.

## Charge observable and degeneracy-safe proof

Let D=Σ_i n_i↑n_i↓ be total doublons, 0≤D≤8 in the fixed sectors. Write H(u)=H₀+uD with energy in t, u=U/t. For any ground pure or mixed state at u, variational evaluation at v gives E(v)≤E(u)+(v−u)⟨D⟩_u. With certified bounds L,U (U here means an energy upper), for v>u, D≥(L(v)−U(u))/(v−u); for v<u, D≤(U(u)−L(v))/(u−v). This does not require a unique ground state. The exact half-filling identity for the probability of single occupancy at a uniformly selected site is S=(N−2⟨D⟩)/16=1−⟨D⟩/8; the mean squared local charge defect (n_i−1)² is 1−S.

At u=2, mean S≤0.725267699810125 (P) or ≤0.6550492241675 (PA). At u=8, S≥0.8697910576643125 (P) or ≥0.8578964295854375 (PA). Thus between u=2 and 8, the guaranteed fixed-boundary increase is at least 0.1445233578541875 (P) or 0.2028472054179375 (PA). Even across boundaries it is at least 0.1326287297753125 (13.26287297753125 percentage points), exactly 424411935281/3200000000000. The internal u=4 and 6 two-sided intervals are also retained in ROWS.log and the independent review. This is average site occupancy, not each site's local density or total-charge variance (particle number fixed).

E_g(u), for either boundary g, is the infimum of affine functions, concave and 8-Lipschitz, hence absolutely continuous and differentiable almost everywhere. Each ground state's D is a supergradient by the variational inequality, so all ground-state D agree with E'_g almost everywhere, including no ambiguity from isolated/measure-zero degeneracy points in the integral. Therefore Δ(a)−Δ(b)=∫_a^b(D_PA−D_P) du, independent of which ground states are selected at nondifferentiable endpoints. Exact interval-average extra doublon count in PA relative to P:

| Coupling interval | Average D_PA−D_P |
|---|---|
| [2,4] | [0.561747705141, 0.561747905141] |
| [4,6] | [0.3057469051635, 0.3057471051635] |
| [6,8] | [0.095156924631, 0.095157124631] |

All three average excesses are strictly positive and decrease. No pointwise ordering of D_PA and D_P, causal thermodynamic claim, bulk charge stiffness/Drude weight, excitation gap, site order or Mott transition follows.

## Immutable source and reproducibility

The underlying eight independent cone proofs and fixed Rayleigh upper certificates are archived in the existing research branch snapshot `e79ab95bf56b428bcf84aa237e029fc67bc4adaa`. The full retrospective source bundle [evidence.tar.gz](evidence.tar.gz) SHA256 60845e3018e06ee6f23543fc7d28cbbeb4ef843708f8610970fe30e5501d6616 contains the first review's original FINAL manifest (fee0b2db87eae910a7940f09fcb5016ae5f544865b2f4138d2ce3daf3efcfcec), source snapshots, alias scan, derivation and exact ROWS.log. All 32 source proof and claim snapshots independently byte-matched their immutable Git objects; full lossless restoration and exact output replay checked.

```sh
mkdir -p restored
tar -xzf evidence.tar.gz -C restored
(cd restored && sha256sum -c FINAL.sha256)
python3 check_sources.py /path/to/research-index restored
python3 restored/derive.py > replay.log
cmp replay.log restored/ROWS.log
```

[Independent second review](INDEPENDENT.md) checked all eight raw model and independent cone sources, exact intervals, concavity/degenerate subgradients, and duplicate aliases; [proof details](INSIGHT.md) and [exact receipt](ROWS.log) are copied unchanged for readable access. No new solver, fit, lattice energy, official result or prospective reservation. This is a separately registered, retrospectively composed physical certificate subordinate to all eight earlier independent ground-energy intervals.
