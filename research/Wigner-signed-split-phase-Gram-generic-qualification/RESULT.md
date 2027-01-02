# Unspent signed-Schur Fourier slack and phase-Gram rank: generic qualification PASS

2027-01-02. This tests a distinct finite lower-bound *method*, not a QMBL energy result. No official instance, new fit, or registry entry was evaluated.

## Mathematical contribution

The existing signed Coulomb split uses the Schur condition |q|² J(q)² ≤ w_hat(q) W(q)² for all nonzero reciprocal frequencies to pay for its quantum-field square. For a finite symmetric set of modes, retain a rigorously verified d(q) ≥ 0 with w_hat−d ≥ 0 and (w_hat−d)W² ≥ |q|²J². The old Cauchy/Gram payment remains valid with the reduced weight; the reserved positive Fourier energy is available exactly once. No real-space minorant, radial compensation, zero mode, kinetic term or harmonic coefficient is added again.

On N particles, L=floor(sqrt(N))+1, m=L² phase columns have a Hermitian Gram matrix of rank ≤N, diagonal one. Its Hilbert–Schmidt norm gives Σ M_q X_q ≥ m²/N−m, X_q=|rho_q|²/N² ∈[0,1], where M_q=(L−|h|)(L−|k|) counts ordered pairs. Both signed directions are included exactly once. For λ≥0, B=λ(m²/N−m)−Σ max(0,λM_q−d_q) is a rigorous lower bound on Σ d_q X_q; exact fractional knapsack yields a matching relaxed primal/dual. The added scaled lower term is B/(2π), divided by r_s in physical Ha/e, at matching density/geometry and under the original signed split hypotheses. Exact density-anchor interpolation still requires actual finite instance source matching. Design and independent mathematical review are in the evidence package.

## Frozen generic experiment

Only archived fit50/fit75 were used, each on artificial N=11 square and artificial N=12 rectangle with aspect ratio 3/2, area πN. Fixed L=4, 48 signed frequencies, 256-bit directed interval arithmetic, downward 10^-18 reserve tick, exact rational primal/dual, no optimization. Independent implementations agreed exactly on all 192 individual reserve fractions and all four B values.

| donor / artificial cell | exact B | B/(2π), approximate |
|---|---:|---:|
| fit50, N11 square | 12686971928161/6875000000000000 | 0.0002937009884 |
| fit50, N12 rectangle 3/2 | 10315782247823/375000000000000000 | 0.0000043781540 |
| fit75, N11 square | 354852185354289/275000000000000000 | 0.0002053690159 |
| fit75, N12 rectangle 3/2 | 14299660098287/187500000000000000 | 0.0000121379285 |

All direct reserve inequalities proved, no zero reserves or unresolved modes. Optimistic upper diagnostics of the *fixed relaxed certificate* are nearly identical; those diagnostics do not bound the actual ground energy or what other windows might achieve. Square examples give a concrete reason for a small source-matched finite prospect, while rectangular gains are much smaller. These are scaled additional contributions, not actual record improvements.

## Independent runs and negative result

* Lane A: native 0, no guard, CPU2, CPU4.158856s, wall4.904372260s, HWM 15,466,496 bytes; 16 controls and 192 direct checks pass. Exact stored-output readback.
* Original Lane B: native 1, CPU3, CPU0.112083s wall0.122139s, no guard. A Python signed parity control used negative powers of −1, producing float and a Fraction constructor rejection. The four-case calculation was never entered. Preserve the complete terminal failure; not a mathematical nonwin.
* Distinct Lane B-prime following prospective independent scope review of one parity-only exact-integer correction: native 0, no guard, CPU3, CPU1.902068s wall1.906054625s, HWM 18,087,936 bytes; 17 controls, 192 direct Schur inequalities and eight primal/dual checks pass. Exact stored-output readback, with original evidence intact. Both successful lanes below original 60s/128MiB caps.

The root comparison of the two stored outputs validated equality of all 192 mode reserves and four exact B endpoints; run evidence/COMPARE.py after extracting the evidence package. The original independently replayed all-q and radial signed-split proof is a dependency, not re-run by this generic qualification.

## Status

PASS for the exact allocation theorem and generic qualification, **not** a new finite lower bound or official record. Next: separate small fixed literal square roster with matching old density anchors, ongoing ownership verification, and independent materiality test; require at least 1 microHa/e strict improvement before any registry update. No promise of a gain, no unrestricted crystallization or phase claim.
