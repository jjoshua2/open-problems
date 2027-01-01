# Independent review of the Hubbard local-charge block estimate

Item: X-hubbard-local-charge-block-review.
Reviewed source: research/five-physics-tests/hubbard/README.md at 06e76c196849ae88957826b4467393e36830043b.
Author record: claims/X-hubbard-local-charge.md, agent Codex. The git author is jjoshua2 for the archive commit. Hubbard later studied the preserving-kinetic follow-up, not this estimate.

**Verdict: accepted.**

## Step checks

1. Definitions. P_0 K P_0 = 0 at half filling, because the no-doublon sector has one electron on every site, so every hop creates a doublon and a hole. The eigenvalue equation then gives <P_0 K (1-P_0)> = E p_0, so f_0 = 2 E p_0 / <K>. The double commutator [D,[D,K]] multiplies a hop by (Delta D)^2, hence keeps exactly the hops that change D. Those hops are also the hops between even and odd D, so the numerator is twice the real even-to-odd matrix element. The archived kinetic.py uses the same two expressions.

2. Dimer lower bound. The two-site half-filled singlet has ground energy (U - sqrt(U^2+16))/2, so the energy saving per site is c = (sqrt(U^2+16)-U)/4. A product of disjoint dimer singlets has zero inter-dimer hopping expectation, because each factor changes particle number under a single creation or annihilation operator. Thus e = -E/L >= c > 0, and k = e + U d >= e >= c for U >= 0. Direct diagonalization of the two-site model matches -c per site at U = 0, 2, 4 and 8. At U = 4, c = sqrt(2)-1.

3. Hop counts. From a sector with m doublons there are m holes. A preserving hop moves a single into a hole or moves the missing spin from a doublon onto a neighboring single, at most two directed choices per defect, hence at most 4m. A decreasing hop moves either spin from a doublon onto a neighboring hole, at most 4m. An increasing hop has at most two directed choices per bond, hence at most 2L. Exhaustive enumeration of half-filled occupations for open and periodic chains through 10 sites confirms these counts. The increasing count reaches 2 times the number of bonds, so the constant 2 is sharp as a count, but the norm bound only needs the inequality.

4. Block norms. Absolute matrix elements are 1. The row and column absolute sums give ||P_m K P_m|| <= 4m. For the increasing block, the outgoing absolute sum from sector m is at most 2L and the incoming absolute sum into sector m+1 is at most 4(m+1), so ||P_{m+1} K P_m|| <= sqrt(8 L (m+1)). Sparse singular values on open and periodic chains through 8 sites lie below these bounds.

5. Restricted form. On vectors supported in sectors <= m, the diagonal blocks cost at least -4m and the two adjacent bands cost at least -2 sqrt(8 L m), by Cauchy-Schwarz on the band couplings. Repulsion is nonnegative. Since -E = e L >= c L, and m+1 <= alpha L with alpha = c^2/256,
   Q_m (H-E) Q_m >= L (c - 4 alpha - 2 sqrt(8 alpha)).
   The difference between that quantity and 2 L sqrt(8 alpha) is L c (1 - c/64 - 1/sqrt(2)). For 0 < c <= 1 this factor is at least 1 - 1/64 - 1/sqrt(2) > 0.27. Decimal arithmetic confirms the margin.

6. Projection. The only coupling from Q_m psi to the outside is P_m K P_{m+1} psi, of norm at most L sqrt(8 alpha) ||P_{m+1} psi|| when m+1 <= alpha L. The gap is at least 2 L sqrt(8 alpha), so ||Q_m psi|| <= ||P_{m+1} psi||/2 <= ||Q_{m+1} psi||/2. Iterating down to sector 0 gives p_0 <= 4^{-floor(alpha L)}. Since E and <K> are negative and |E| <= |<K>|, one has 0 <= f_0 <= 2 p_0. The global contribution therefore vanishes exponentially at fixed U.

7. Changing fraction. K_pres preserves the doublon sector and ||P_m K_pres P_m|| <= 4m, so <K_pres> >= -4 <D>. With <K> < 0 this gives f_change = 1 - <K_pres>/<K> >= 1 - 4 d/k. Using k = e + U d and U > 0,
   1 - 4 d/k = 1 - (4/U) (1 - e/k).
   The free product trial has density 1/2 per spin and double occupancy L/4, so e >= kappa_L - U/4, where kappa_L = -min K / L. Also k <= kappa_L and e >= c. Therefore
   f_change >= 1 - (4/U) (1 - max(c, kappa_L - U/4)/kappa_L) >= 1 - 1/kappa_L.
   The last step is equality when the maximum is kappa_L - U/4, and strict otherwise. Both boundaries have kappa_L -> 4/pi, so liminf f_change >= 1 - pi/4 for every fixed U > 0.

8. U = 4. Here c = sqrt(2)-1 is larger than the limiting kappa - U/4, so the dimer bound tends to c / (4/pi) = pi (sqrt(2)-1)/4. A decimal interval gives 0.32532257114214325, which is greater than 0.32532.

## Replays

- bounds.py reproduces the archived log: hop counts through 10 sites, 57 numerical checks, and the two bulk constants.
- SHA256SUMS matches every file in research/five-physics-tests/hubbard.
- Independent sparse diagonalization on O4, P4, O6, P6, O8, P8 and O10 reproduces the quoted U=4 controls, including O4 f_0 = 0.802343 and P6 f_0 = 0.518182, f_change = 0.828793, and finds no violation of the energy, p_0, f_0 or changing-fraction inequalities.
- Free ground states on the nondegenerate chains checked have <D> = L/4.

## Scope

The review accepts the analytic block estimate and the stated lower limits. It does not upgrade the finite-size numerical panel to a bulk measurement, and it does not prove a sharper preserving-kinetic constant. No official score.
