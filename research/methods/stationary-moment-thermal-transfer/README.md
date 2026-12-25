# Stationarity turns a ground-space moment proof into a finite-temperature observable bound

## General transferable lemma

In a finite system let h=H/N, e0=min spectrum(h), K=h-e0>=0. Suppose 0<=t<=b I and the audited Hamiltonian inequalities establish K>=κ(t−a I), κ>0. Let D be a valid upper bound for ||[t,[K,t]]||/2. For any stationary density operator ρ (meaning [ρ,H]=0), write δ=TrρK. Then

Trρ tKt = (1/2)Trρ[t,[K,t]] + Re Trρ t²K <= D+b²δ.

The sharper δ rather than √δ dependence is justified because ρK is positive semidefinite when ρ commutes with K; 0<=t²<=b² I bounds its trace product. In a nonstationary state this replacement is not valid; use the previous independent Cauchy–Schwarz bound (b²√(||K||δ)) instead. Sandwich K>=κ(t−a) with t and apply Jensen to the spectral distribution of nonnegative t:

κ[(Trρ t²)^(3/2) − a Trρ t²] <= D + b²δ.

A certified upper δ0 supplies a monotonic cubic root v in [max(a,0),b] (use b trivially if a>=b) with v²(v−a)>=(D+b²δ0)/κ, or use b directly when the inequality gives no strict root below b. Then Trρ t²<=v². Also Trρ t<=min(b,a+δ0/κ). Combine both with the observable's angular-momentum identity and retain the best valid result instead of forcing the new moment bound.

For the full finite Gibbs state at T>0 and k_B=1, δ = (E−E0)/N <= T log d where d is onsite dimension, because F<=E0 by the variational principle and S<=N log d. This needs **no lower energy gap** or excitation-spectrum estimate. At T=0 use any density supported in the ground eigenspace. A restricted-sector Gibbs state is only covered by substituting a certified corresponding sector excess (or proving the unrestricted ground energy occurs in the sector); no automatic ensemble equivalence. This lemma supplies a whole temperature interval whenever the upper bound is monotone in δ0.

## Fresh actual finite square J1–J2 calibration

Use three independently audited 8×8 periodic physical spin-½ anchors from [previous exact finite macro proof](../../certified-square-j1j2-checkerboard-macro-neel) commit 54bd118700ca49c5bc03f6255e11372db1056ecf, source rows blob 8d24044add9a1d4fd8a500a76aba50aab17ee8d4. It established H_diag/N>=−1.5+4t, t=(s_A+s_B)/N<=1/2, positive secant κ=4(J−k) and a=(U−L(k)+1.5(J−k))/κ, D=5 C_cross/N², C_cross=3/2. The normalized vector M_stag²/N² <= t²+2t/N. Universal ceiling 17/64. Since ln2<7/10 (exact elementary positive exponential sum), δ0=(7/10)T.

The standalone BigInt checker recomputes a from exact U/L sources, certifies the 10^-9 root enclosure by adjacent rational inequalities, reproduces all three original zero-temperature roots exactly, and verifies 18 finite rows. Selected sufficient ceilings, shown rounded outward for readability:

| Actual J₂/J | T=0 | T/J=.05 | T/J=.10 | T/J=.20 |
|---|---:|---:|---:|---:|
| .4 | .252158 | .265625 (nonwin) | .265625 (nonwin) | .265625 (nonwin) |
| .9 | .149480 | .178322 | .202240 | .242525 |
| 1 | .126673 | .156819 | .181160 | .221606 |

All 15 positive-temperature rows retained, 12 strict and 3 nonwins. For example .4 is still strict at .01 and .025; the mean-only bound overtakes the moment bound at .025, so the checker selects the best. At J=1 and T=.05 the exact cap .156819 is ~41% below the finite universal ceiling. This is a bound on magnitude of a **finite** spin observable; it does not show absence of weak order, stripe selection, true critical temperature or any finite-to-infinite phase inference. In 2D SU2 models known positive-temperature symmetry restrictions are stronger for the infinite-system spontaneous order question; this experiment deliberately concerns the actual finite cells. No change to any energy bound or public issue.

Independent alternate Fraction checker passed all 18 rows and exact source anchors. An explicit nonstationary 2×2 counterexample confirms the δ simplification would fail without [ρ,K]=0. See [audit](INDEPENDENT_AUDIT.md) and [alternate checker](independent_verify.py). Run `node verify.js` to regenerate `rows.json`. 
