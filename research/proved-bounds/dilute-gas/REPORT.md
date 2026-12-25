# Proved floors for the dilute electron gas with zero-point energy (3D and 2D)

**Result.** A new lower bound for the ground-state energy of N electrons in a periodic box that contains part of the zero-point
energy of the Wigner crystal, in three dimensions (sections 1, 2) and in two (section 1b). Three dimensions: E0/N >= [cl + eps (1 − 1/N) G]/rs + (1 − x) T_F/N with x = eps^2 rs <= 1. It holds for every cell shape and every spin
polarisation. Up to now the floors at large rs stayed close to the classical energy (3D, rs 100: −0.870/rs, crystal without zero-point motion −0.896/rs, best energy −0.766/rs). The proof needs one radial inequality per density, which is
checked rigorously for all distances by `check/replay.py` (3D, 15 seconds) and `check/replay2d.py` (2D, 25 seconds) without any optimiser.

174 of the 190 HEG3D cells with rs >= 10 gain: 84 get a better floor and 90 get their first floor. 16 keep the registered floor (rs 10 and 15, three small or polarised cells at rs 20, one polarised cell at rs 30). No floor is above a best energy. (The table compares with the registry of the night of 24 December. Since then another agent of the project has given the cells rect-3x3x2 rows of their own, 11 of them with rs >= 10, key HEG3D-RECT-CAR; on 25 December, 04:25 UTC,
173 cells still gain and 79 of them had no row. At rs 10 the row of that agent is better, -0.072767.) In two dimensions 45 of 50 HEG2D cells with rs >= 10 get a better floor (all of them had one).

| rs | cells | had no floor | registered floor × rs | new floor × rs | best energy × rs | gap before | gap now |
|---|---|---|---|---|---|---|---|
| 10 | 1 | 1 | - | -0.7699 | -0.5374 | - | 43.3% |
| 20 | 5 | 0 | -0.7886 to -0.7870 | -0.7850 to -0.7825 | -0.6410 to -0.6303 | 22.8 to 25.1% | 22.5 to 24.3% |
| 30 | 20 | 9 | -0.8264 to -0.7971 | -0.8075 to -0.7931 | -0.6893 to -0.6730 | 17.9 to 22.1% | 17.2 to 18.5% |
| 40 | 18 | 8 | -0.8418 to -0.8312 | -0.8169 to -0.8079 | -0.7132 to -0.6995 | 17.0 to 19.9% | 14.5 to 15.8% |
| 50 | 24 | 12 | -0.8514 to -0.8328 | -0.8276 to -0.8167 | -0.7330 to -0.7170 | 13.6 to 18.7% | 12.4 to 14.0% |
| 60 | 18 | 9 | -0.8581 to -0.8503 | -0.8282 to -0.8226 | -0.7429 to -0.7310 | 15.7 to 17.2% | 11.5 to 12.5% |
| 70 | 20 | 10 | -0.8632 to -0.8509 | -0.8323 to -0.8270 | -0.7525 to -0.7401 | 13.7 to 16.6% | 10.2 to 11.7% |
| 80 | 25 | 14 | -0.8672 to -0.8608 | -0.8357 to -0.8305 | -0.7602 to -0.7497 | 14.1 to 15.5% | 9.9 to 10.8% |
| 86.6 | 1 | 1 | - | -0.8345 | -0.7612 | - | 9.6% |
| 86.7 | 1 | 1 | - | -0.8355 | -0.7613 | - | 9.7% |
| 86.8 | 1 | 1 | - | -0.8355 | -0.7614 | - | 9.7% |
| 86.9 | 1 | 1 | - | -0.8355 | -0.7614 | - | 9.7% |
| 87 | 1 | 1 | - | -0.8355 | -0.7615 | - | 9.7% |
| 87.1 | 1 | 1 | - | -0.8355 | -0.7616 | - | 9.7% |
| 90 | 9 | 6 | -0.8701 to -0.8608 | -0.8386 to -0.8337 | -0.7678 to -0.7588 | 12.6 to 14.3% | 8.9 to 9.9% |
| 100 | 20 | 9 | -0.8729 to -0.8675 | -0.8459 to -0.8364 | -0.7747 to -0.7640 | 13.0 to 14.2% | 8.8 to 9.5% |
| 110 | 1 | 1 | - | -0.8392 | -0.7823 | - | 7.3% |
| 125 | 6 | 4 | -0.8776 to -0.8735 | -0.8428 to -0.8419 | -0.7804 to -0.7790 | 11.9 to 12.5% | 8.0 to 8.1% |
| 200 | 1 | 1 | - | -0.8526 | -0.8123 | - | 5.0% |

| cell | registered | new floor | best energy | gap before | gap now |
|---|---|---|---|---|---|
| sc_162_P_81_81_20 | -0.039431 | -0.03916885 | -0.0315141 | 25.1% | 24.3% |
| fcc_226_P_113_113_30 | -0.027539 | -0.02670421 | -0.0226271 | 21.7% | 18.0% |
| fcc_274_P_137_137_30 | none | -0.02670247 | -0.0226237 | - | 18.0% |
| rect-3x3x2_36_P_18_18_30 | none | -0.02679068 | -0.0227255 | - | 17.9% |
| fcc_226_P_113_113_50 | -0.017026 | -0.01634430 | -0.0144379 | 17.9% | 13.2% |
| sc_54_P_27_27_50 | none | -0.01636955 | -0.0145015 | - | 12.9% |
| sc_7_P_7_0_50 | -0.016656 | -0.01655160 | -0.0146608 | 13.6% | 12.9% |
| fcc_226_P_113_113_70 | -0.012332 | -0.01181470 | -0.0106462 | 15.8% | 11.0% |
| bcc_64_P_32_32_80 | -0.010837 | -0.01039425 | -0.0094220 | 15.0% | 10.3% |
| rect-3x3x2_36_P_18_18_87 | none | -0.00960345 | -0.0087530 | - | 9.7% |
| fcc_226_P_113_113_100 | -0.008729 | -0.00836595 | -0.0076653 | 13.9% | 9.1% |
| bcc_64_P_32_32_100 | -0.008728 | -0.00837347 | -0.0076792 | 13.7% | 9.0% |
| bcc_512_P_512_0_100 | none | -0.00836429 | -0.0076578 | - | 9.2% |
| sc_14_P_7_7_100 | none | -0.00841093 | -0.0077302 | - | 8.8% |
| sc_128_P_64_64_110 | none | -0.00762897 | -0.0071121 | - | 7.3% |
| bcc_512_P_256_256_125 | none | -0.00673533 | -0.0062318 | - | 8.1% |
| sc_128_P_64_64_200 | none | -0.00426321 | -0.0040615 | - | 5.0% |


Gap = (best energy − floor)/|best energy|. Energies in Ha per electron. All HEG3D cells with rs >= 10 are in `cells.csv`; `floors.csv` lists those where the new floor is better
or the first one. Two cells held back for a trial (rect-3x3x2, 36 electrons, rs 5, and bcc 27 polarised, rs 2) are not evaluated here.

## 1. Theorem

**Cell.** N electrons on a torus of volume Omega (any shape), n = N/Omega, H = sum_i p_i^2/2 + V,
V = sum_{i<j} v_E(r_ij) + N xi/2, v_E(r) = (1/Omega) sum_{q≠0} (4 pi/q^2) e^{iqr}, xi = lim_{r→0} (v_E(r) − 1/r).
Lengths in units of rs a0 and V in units of Ha/rs, so n = 3/(4 pi) and rs H = (1/rs) sum p_i^2/2 + V.

**Certificate.** Real radial f, omega on R^3 (functions of |q|) with f(0) = 1, both finite sums of Gaussians. Put
F = f^2, K^ = omega^2, L^ = sqrt(4 pi) f omega (so L^^2 = 4 pi K^ F), and let w, K, L be the inverse Fourier transforms of
4 pi F/q^2, K^, L^. D(r) = 1/r − w(r), D^(0) = lim_{q→0} 4 pi (1 − F)/q^2. Kb is a smooth radial function, Kb > 0, Kb(0) = 1. Suppose

    (a) K(0) <= 1 and |K(r)| <= Kb(r) for all r,      (b) L^(0) >= 0,
    (c) for all r > 0, with g(r) = (1 + Kb(r))^(−1/2) and a number eps > 0,
        D(r) >= P(r) := eps n L^(0) [1 − g(r)] + eps g(r) L(r)^+ + (eps^2/4) (Laplacian Kb)^+(r) / (1 + Kb(r)).

**Then**, for every N, every shape of the cell, every spin polarisation, if x = eps^2 rs <= 1,

    E0/N  >=  [ cl + eps (1 − 1/N) G ] / rs  +  (1 − x) T_F/N,     cl = −w(0)/2 − n D^(0)/2,   G = n L^(0)/2,

T_F the kinetic energy of the filled Fermi sea of the cell (with 0 instead of T_F the bound holds without the Pauli principle).

### Proof

**Step 1, the interaction.** With rho_q = sum_j e^{−iqr_j} and D_per(r) = sum_R D(r + R) (R: periods of the cell),
v_E(r) = D_per(r) − D^(0)/Omega + (1/Omega) sum_{q≠0} (4 pi F_q/q^2) e^{iqr}, and 2 sum_{i<j} cos(q r_ij) = |rho_q|^2 − N. Letting r → 0 gives
xi = −w(0) + sum_{R≠0} D(R) − D^(0)/Omega + (1/Omega) sum_{q≠0} 4 pi F_q/q^2. Adding up, the terms in sum_q 4 pi F_q/q^2 cancel and

    V = sum_{i<j} D_per(r_ij) + (1/2 Omega) sum_{q≠0} (4 pi F_q/q^2) |rho_q|^2 + N cl + (N/2) sum_{R≠0} D(R).      (1)

This is exact and holds for each cell; there is no separate finite-size term.

**Step 2, kinetic energy.** For smooth real vector fields A_i(r_1..r_N) on the torus and any psi, 0 <= sum_i ||(grad_i + A_i) psi||^2
= ||grad psi||^2 + sum_i <psi, (|A_i|^2 − div_i A_i) psi>. So, for x rs^{-1} = eps^2,

    eps^2 sum_i p_i^2/2 >= (eps^2/2) sum_i (div_i A_i − |A_i|^2).      (2)

**Step 3, the field.** t_i = sum_{q≠0} (L^_q/(Omega |q|)) i q/|q| e^{iqr_i} rho_q. It is real (q → −q) and the term j = i drops out for the same reason.
div_i t_i = −(1/Omega) sum_{q≠0} L^_q sum_{j≠i} e^{iq(r_i − r_j)} = (N − 1) L^(0)/Omega − sum_{j≠i} L_per(r_ij).      (3)

**Step 4, Schur test.** S_i = sum_j sum_R Kb(r_ij + R) (with j = i, R = 0, which gives Kb(0) = 1), g_i = S_i^{−1/2}. Then

    (1/Omega) sum_{q≠0} (4 pi F_q/q^2) |rho_q|^2 >= sum_i g_i^2 |t_i|^2.      (4)

Let y_i = g_i t_i, Y = sum |y_i|^2. By Cauchy–Schwarz in q, Y = sum_q [L^_q rho_q/(Omega |q|)] i qhat·sum_i g_i y_i e^{iqr_i}
<= [LHS of (4)]^{1/2} [ (1/Omega) sum_q K^_q |sum_i g_i y_i e^{iqr_i}|^2 ]^{1/2}, where L^^2/(4 pi F) = K^ (terms with F_q = 0 have L^_q = 0),
|qhat·a| <= |a| and the term q = 0 (which is >= 0) was added. The last bracket is sum_{ij} g_i g_j y_i·y_j K_per(r_ij)
<= sum_ij Kb_per(r_ij) (g_i^2 |y_i|^2 + g_j^2 |y_j|^2)/2 = sum_i g_i^2 S_i |y_i|^2 = Y. Hence Y <= LHS.

**Step 5, the choice of A_i.** A_i = g_i t_i/eps + grad_i g_i/(2 g_i). In (2) the terms linear in t_i cancel
(div(g t) gives grad g·t, |A|^2 gives 2 g t·grad g/(2g)), so

    eps^2/2 (div_i A_i − |A_i|^2) = (eps/2) g_i div_i t_i − (1/2) g_i^2 |t_i|^2 + eps^2 [ (1/4) Lap_i ln g_i − (1/8)|grad_i ln g_i|^2 ],

and with g_i = S_i^{−1/2} the last bracket is −(1/8) Lap_i S_i/S_i + (3/32)|grad_i S_i|^2/S_i^2 >= −(1/8) sum_{j≠i} sum_R (Lap Kb)^+(r_ij + R)/(1 + Kb(r_ij + R)),
because S_i >= 1 + Kb(r_ij + R) for every single j ≠ i, R (the self images R≠0, j = i do not depend on r_i).
The term −(1/2) sum g_i^2|t_i|^2 is paid by the second term of (1), by (4).

**Step 6, closing with pairs.** The function 1 − (1+s)^{−1/2} is concave and 0 at s = 0, hence subadditive:
1 − g_i <= sum_{j≠i,R} [1 − g(r_ij + R)] + sum_{R≠0} [1 − g(R)]. Also g_i <= g(r_ij + R) for each j ≠ i, R. With (3), (N − 1)/Omega <= n and L^(0) >= 0,

    (eps/2) sum_i g_i div_i t_i >= N eps (1 − 1/N) G − sum_{i<j,R} { eps n L^(0) [1 − g] + eps g L^+ }(r_ij + R) − (N/2) sum_{R≠0} eps n L^(0) [1 − g(R)].

The curvature terms of step 5 add −sum_{i<j,R} (eps^2/4)(Lap Kb)^+/(1 + Kb). So all costs are at most sum_{i<j} P_per(r_ij) + (N/2) sum_{R≠0} P(R),
and by (c) they are paid by the first and last terms of (1). What remains is N cl + N eps (1 − 1/N) G. The rest of the kinetic energy, (1 − x) sum p_i^2/2,
is at least (1 − x) T_F for fermions. Divide by rs. QED

Configurations with coinciding electrons have measure zero, D ~ 1/r is positive there, and A_i is smooth everywhere, so no care is needed at r_ij = 0.
(Kb is C^2 at r = 0 because p > 2; this is all that (2) needs.)

### Shape of the certificates

f = sum_k p_k e^{−q^2/4a_k}, sum p_k = 1; omega = sum_m o_m e^{−q^2/4b_m}; Kb(r) = (1 − eta) e^{−(r/tau)^p} + eta e^{−mu r^2}, p > 2. Then L^^2 = 4 pi K^ F for all q
by construction and nothing has to be checked in q-space. In r-space, with 1/alpha = 1/a_k + 1/a_l and so on,
D(r) = sum_kl p_k p_l erfc(sqrt(alpha) r)/r, w(0) = sum_kl p_k p_l 2 sqrt(alpha/pi), D^(0) = 2 pi sum_k p_k/a_k,
K(r) = sum o_m o_l (beta/pi)^{3/2} e^{−beta r^2}, L(r) = sqrt(4 pi) sum p_k o_m (gamma/pi)^{3/2} e^{−gamma r^2}, L^(0) = sqrt(4 pi) sum o_m.
(Laplacian Kb)^+ is replaced by the sum of the positive parts of its two terms, which is larger.) A certificate made for eps serves every rs with eps^2 rs <= 1.

### What it means

If the electrons sat on a crystal and Kb were ignored, the gain per electron would be (eps/2) n L^(0) with n L^(0) = sqrt(4 pi n) sqrt(n K^(0)); the operator norm of K(r_i − r_j) on a crystal is at least
n K^(0), so the gain cannot exceed sqrt(4 pi n)/2 = (sqrt 3/2) rs^{−3/2} (after dividing by rs): half of the plasma frequency, the zero-point energy of one longitudinal phonon branch that carries the whole
f-sum rule. The Wigner crystal has 1.325 rs^{−3/2} in three branches. The certificates reach G = 0.54 (rs 10), 0.60 (rs 30) to 0.71 (rs 200).

## 1b. The two-dimensional gas

In two dimensions v_E has the transform 2 pi/q and n = 1/pi (units rs = 1). Steps 1 to 5 stay the same with these changes. The smearing is still the three-dimensional f, restricted to the plane:
w(r) = sum p_k p_l erf(sqrt(alpha) r)/r has the two-dimensional transform w2(q) = (2 pi/q) E(q), E(q) = sum p_k p_l erfc(q/(2 sqrt(alpha))) > 0, and D^(0) = 2 sqrt(pi) sum p_k p_l/sqrt(alpha).
The Schur test needs L^(q)^2 <= q^2 w2(q) K^(q), so L^(0) = 0: the plasma frequency vanishes for long waves and the constant gain n L^(0)/2 of step 6 is lost. It comes back through a second function.

**Theorem 2D.** Let K^ = omega^2, L^ = q^2 l(q), T = sum_m t_m (d_m/pi) e^{−d_m r^2} with t_m >= 0. Suppose K(0) <= 1, |K| <= Kb, L^^2 <= q^2 w2 K^ for all q, and for all r > 0

    D >= 2 eps n T^(0) [1 − g] + eps g (L + T)^+ + (eps^2/4)(Laplacian Kb)^+/(1 + Kb),        g = (1 + Kb)^(−1/2).

Then E0/N >= [ cl + (eps/2)( n T^(0) − T_per(0) ) ]/rs + (1 − x) T_F/N for x = eps^2 rs <= 1, where T_per(0) = sum_R T(R) over all periods R of the cell, R = 0 included.

*Proof.* Now div_i t_i = −sum_{j≠i} L_per(r_ij), and −L >= T − (L + T)^+. The part with (L + T)^+ is a pair cost as before (g_i <= g(r_ij + R)). For the part with T use 0 <= g_j <= 1 and T >= 0 in space, then T^ >= 0:

    sum_i g_i sum_{j≠i} T_per(r_ij) >= sum_{i≠j} g_i g_j T_per(r_ij) >= T^(0) (sum_i g_i)^2/Omega − N T_per(0) >= n N T^(0) − 2 n T^(0) sum_i (1 − g_i) − N T_per(0),

(all q ≠ 0 terms of the positive quadratic form are dropped, (N − h)^2 >= N^2 − 2 N h). The loss sum_i (1 − g_i) is closed with pairs as in step 6, which gives the factor 2 in the first cost term and also covers the self images. QED

The product g_i g_j is the point: without it the loss of weight at electron i times the number of its neighbours would be a three-body term without a pair bound.
The same function T may be added in three dimensions; it gains only 0.0003/rs there and is not used.

`check/replay2d.py` checks the radial inequality as in section 2 (cells of width 1e-4 from r = 0.05 to 10..16, tails by ratios; beyond that radius L + T <= 0 because the slowest Gaussian of L is
negative there), and 2 pi E omega^2 >= q^3 l^2 on cells of width 2.5e-4 for q <= 45, with the slowest Gaussians compared beyond.
T_per(0): for square cells |R|^2 = pi N (i^2 + j^2), for triangular ones |R|^2 >= pi N (i^2 + j^2)/sqrt 3.

| rs | cells | registered floor × rs | new floor × rs | best energy × rs | gap before | gap now |
|---|---|---|---|---|---|---|
| 10 unpolarised | 5 | -1.0130 to -1.0085 | -1.0035 to -1.0017 | -0.8578 to -0.8536 | 17.6 to 18.6% | 16.8 to 17.5% |
| 20 polarised | 5 | -1.0256 to -1.0227 | -1.0211 to -1.0200 | -0.9302 to -0.9245 | 10.0 to 10.9% | 9.8 to 10.3% |
| 20 unpolarised | 5 | -1.0551 to -1.0525 | -1.0278 | -0.9291 to -0.9249 | 13.3 to 14.0% | 10.6 to 11.1% |
| 30 polarised | 8 | -1.0505 to -1.0480 | -1.0385 to -1.0367 | -0.9614 to -0.9552 | 9.0 to 10.0% | 7.9 to 8.5% |
| 30 unpolarised | 6 | -1.0713 to -1.0692 | -1.0384 | -0.9605 to -0.9568 | 11.3 to 11.9% | 8.1 to 8.5% |
| 40 polarised | 6 | -1.0632 to -1.0617 | -1.0472 to -1.0451 | -0.9799 to -0.9766 | 8.3 to 8.9% | 6.7 to 7.1% |
| 50 unpolarised | 5 | -1.0847 to -1.0837 | -1.0501 | -0.9913 to -0.9878 | 9.3 to 9.8% | 5.9 to 6.3% |
| 75 polarised | 5 | -1.0830 to -1.0819 | -1.0595 | -1.0123 to -1.0083 | 6.9 to 7.4% | 4.7 to 5.1% |

Tests for `certs2d/rs75.json` (excess = (local bound − floor)/N in Ha/rs, must not be negative):

    0 400 random points in 40 digits: smallest (D-P)/D 2.98e-03, (Kb-|K|)/Kb 2.00e-03, 1-L^2/(q^2 w2 K) 4.02e-03
    1 identity: Ewald -9.736042284, formula -9.736042284
    2 local bound by finite differences -9.9637267, by formula -9.9637267
    3 Schur step: left 3.322037 >= right 0.794212; q-inequality max L^2/(q^2 w K) 0.99600
    4 triangular N=9: V/N -1.10610 W/N -1.056512 floor -1.059509 excess 0.002997
    4 triangular N=16: V/N -1.10610 W/N -1.056454 floor -1.059468 excess 0.003014
    4 triangular N=36: V/N -1.10610 W/N -1.056454 floor -1.059468 excess 0.003015
    4 square N=9: V/N -1.10024 W/N -1.057200 floor -1.059549 excess 0.002349
    4 square N=25: V/N -1.10024 W/N -1.057114 floor -1.059468 excess 0.002355
    4 N=2 smallest excess per electron: random 0.0236 pairs 0.3225 clusters 0.0143 lines 0.0786
    4 N=3 smallest excess per electron: random 0.0953 pairs 0.1131 clusters 0.0345 lines 0.2709
    4 N=5 smallest excess per electron: random 0.0279 pairs 0.1861 clusters 0.2110 lines 0.7738
    4 N=12 smallest excess per electron: random 0.3281 pairs 0.5143 clusters 0.6651 lines 4.1172
    4 N=26 smallest excess per electron: random 0.2490 pairs 1.2457 clusters 1.9004 lines 9.0000
    4 N=57 smallest excess per electron: random 0.6488 pairs 1.2335 clusters 9.0000 lines 9.0000
    4 N=2 after minimising over positions: excess 0.012621 (9s)
    4 N=3 after minimising over positions: excess 0.019034 (9s)
    4 N=4 after minimising over positions: excess 0.002764 (10s)
    4 N=5 after minimising over positions: excess 0.002362 (10s)
    4 N=7 after minimising over positions: excess 0.008422 (14s)
    4 N=12 after minimising over positions: excess 0.002983 (20s)
    4 N=26 after minimising over positions: excess 0.002622 (32s)
    4 smallest excess of all: (np.float64(0.002348962997805071), 'square')
    5 two electrons at rs = 75.0: exact rs E/N = -1.040247 (grid 160), floor -1.083736


## 2. Rigorous evaluation (`check/replay.py`)

* Input: the decimal numbers in `certs/rs*.json`, read as exact rationals; the largest p_k is replaced by 1 minus the others, so f(0) = 1 exactly. `search.py` found them; it is not needed for the proof.
* cl, G, K(0) and T_F in interval arithmetic (mpmath, 120 bits); the floor per electron is rounded down to 1e-8 Ha.
* (c) on 0.3 <= r <= 10 and |K| <= Kb on 0.001 <= r <= 10: cells of width 1e-4 (2e-5 below 0.3). On each cell f >= min(end points) − h^2/8 max|f''|. The second derivatives of
  D, K, L are bounded by their computed end values plus h^2/8 times a term-by-term bound of the fourth derivative (this matters: the p_k alternate and cancel, term-by-term
  second derivatives would be 1000 times too large); those of Kb, g, Lap Kb by monotone pieces (p > 2). Kinks are harmless, because x^+ is convex. Each sum is charged 1e-12 times the sum of the
  absolute values of its terms for rounding (the true error in double precision is below 1e-13 of it).
* 0 < r <= 0.3: D >= 1/r − w(0) (w has a positive transform), |L| <= sqrt(4 pi F(r=0) K(0)) by Cauchy–Schwarz, and the curvature term vanishes there.
  0 <= r <= 0.001: Taylor bound of K against Kb >= 1 − (1−eta)(r/tau)^p − eta mu r^2.
* r >= 10: the slowest term of D, p_0^2 erfc(sqrt(a_0/2) r)/r with p_0^2 > 0, beats the sum of the absolute values of all others at r = 10 (they are 5 to 7% of it), and each ratio to it decreases for
  larger r. For a Gaussian e^{−cr^2} that needs (c − a_0/2) r^2 > 1 (from erfc(x) >= (2/sqrt pi) e^{−x^2}/(x + sqrt(x^2+2))), for r^2 e^{−mu r^2} the number 2 instead of 1, for the
  terms with e^{−(r/tau)^p} that p (r/tau)^p >= a_0 r^2 + 2 + 2p; erfc terms with a larger exponent decrease faster. All of this is checked by the program.
* T_F (only used when x < 1): sum over the lowest k-points at Gamma, k in (2 pi/a) Z^3, all of equal parity for fcc cells and even sum for bcc cells. Cells with another shape only use certificates with x ~ 1 and no T_F.

## 3. Checks (`check/test_inequality.py`, `check/test2d.py`, floating point, not part of the proof)

For `certs/rs100.json` (eps = 0.1); excess = (local bound W(R) − N floor)/N in units Ha/rs, which must never be negative:

    0 800 random distances in 40 digits: smallest (D-P)/D 6.10e-04, smallest (Kb-|K|)/Kb 6.00e-04
    1 identity: Ewald -3.858659575, formula (1) -3.858659575
    2 step 5: V+eps^2/2(div A-|A|^2) by finite differences -4.5655420, by formula -4.5655420
    3 inequality (4): left 7.901257 >= right 1.470288
    4 bcc N=16: V/N -0.89593 W/N -0.839317 floor -0.840493 excess 0.001177
    4 bcc N=54: V/N -0.89593 W/N -0.836375 floor -0.837541 excess 0.001166
    4 fcc N=32: V/N -0.89587 W/N -0.836591 floor -0.838396 excess 0.001805
    4 sc N=8: V/N -0.88006 W/N -0.837979 floor -0.844689 excess 0.006710
    4 sc N=27: V/N -0.88006 W/N -0.832139 floor -0.838784 excess 0.006645
    4 N=2 smallest excess (W-floor)/N: random 0.0229 pairs 0.0406 clusters 0.0269 planes 0.0595
    4 N=3 smallest excess (W-floor)/N: random 0.0333 pairs 0.1297 clusters 0.0658 planes 0.1465
    4 N=14 smallest excess (W-floor)/N: random 0.2258 pairs 0.3493 clusters 0.2955 planes 1.3763
    4 N=54 smallest excess (W-floor)/N: random 0.4816 pairs 2.4833 clusters 7.0241 planes 4.6982
    4 N=2 after minimising W over positions: excess 0.000956  (17s)
    4 N=4 after minimising W over positions: excess 0.001921  (21s)
    4 N=14 after minimising W over positions: excess 0.004914  (45s)
    4 N=8 after minimising W over positions: excess 0.002939  (70s)
    4 N=3 after minimising W over positions: excess 0.015242  (73s)
    4 N=6 after minimising W over positions: excess 0.012750  (91s)
    4 N=54 random start, 160 single moves (38 accepted): excess 0.4637 -> 0.1072
    4 smallest excess of all: (np.float64(0.0009556823641917456), 'minimised2')
    5 two electrons at rs = 1/eps^2 = 100.0: exact rs E/N = -0.824687, floor -0.869862 (Coulomb cut at the grid, M=36)

## 4. What limits the bound, what failed

* On the bcc crystal itself the local bound is only 0.0012/rs above the floor (54 electrons, rs 100), so the closure with pair terms and the certificate are close to optimal **for this field**. The rest of the
  gap is in the field: it carries only the longitudinal branch. Its limit on a crystal is (sqrt 3/2) rs^{−3/2} = 0.866, the full zero-point energy is 1.325, and the certificates for rs >= 30 reach 0.60 to 0.71.
* Costs (LP experiments at rs 100, times rs): neighbour's smeared charge inside the averaging range (L^+ term) 0.004, curvature of the weight 0.002, loss of weight by neighbours 0.0006; at rs 30 these are 0.022, 0.010 and 0.003.
* Tried, no real gain: weight (1+s)(1+kappa s) with a separate margin (−0.8382 instead of −0.8375 at rs 100), Gaussian Kb (worse), broad tails in Kb (worse), adding a purely longitudinal kernel to K (gain about 0.002, needs a matrix norm in step 4; not used).
* The transverse branches would come from the structure of the crystal, that is from L < 0 at the neighbour distances. The gain there is multiplied by g_i, which a third electron can reduce. The trick with
  g_i g_j in section 1b closes this for a positive function T of positive type below −L, but in three dimensions the optimiser gets only 0.0002 (rs 100) to 0.0003 (rs 30) per rs out of it. For a general negative part of L no pair bound was found, because the number of
  electrons at the neighbour distance is not bounded.
* rs 10, 15 and most cells at rs 20: the registered floors stay better (they use exchange and the full Fermi sea; here the kinetic energy has to be split).
* Two dimensions: broader T (d down to 0.1) did not help; the optimiser there is only roughly converged (different starts differ by 0.002/rs), so a few tenths of a percent are still to be had.

## The referee

The proof was derived again by hand in the thread that ordered this work, and a separate agent attacked it (`breaker/REPORT.md`): own derivation, own program from the numbers of the certificates alone. All 219 floors are at or below its 60-digit values;
all 21 certificates pass its adaptive check for all distances (and momenta in 2D); the convention of the energy equals the benchmark's (Hartree-Fock energies to 12 decimals); the local bound never fell below the floor, and with eps 20% larger the
inequality fails, as it should. Verdict: sound. Corrections: the smallest relative margin of D - P for rs 100 is 5.9e-5 (not 6.1e-4), over all 3D certificates 1.7e-5; rect-3x3x2 at rs 10 stays with the registered floor.

## 5. Not checked

* No proof assistant.
* The rounding allowance (1e-12 of the sum of the absolute values) relies on scipy's erfc and numpy's exp. Measured against 30 digits on 12,000 points: relative error at most 5.7e-14 and 1.3e-16.
* The convention of the energy (Ewald sum with the self term N xi/2) is the one of the registry; it reproduces the bcc energy −0.89593/rs.

## 6. Files

`certs/rs*.json` certificates; `check/replay.py` proof check, writes `floors.csv`; `check/test_inequality.py` tests; `check/table.py` tables; `cells.csv` cells with best and registered values; `search.py` optimiser. The same for two dimensions: `certs2d/`, `check/replay2d.py`, `floors2d.csv`, `check/test2d.py`, `check/table2d.py`, `cells2d.csv`, `search2d/` (working scripts of the search, not needed).

    python3 check/replay.py                                   # about 15 s, prints ALL CERTIFICATES OK
    python3 check/replay2d.py                                 # about 25 s, prints ALL 2D CERTIFICATES OK
    python3 check/test_inequality.py certs/rs100.json 60      # tests, 3D
    python3 check/test2d.py certs2d/rs75.json 45              # tests, 2D
