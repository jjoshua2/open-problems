# Projected t-J 3×3 translated scalar gauges with exact finite open clipping

Independent exact review passed; see AUDIT.md and audit archive. No phase, long-range order, or exact ground-energy claim. New substantive cross-Hamiltonian transfer from the previously audited Hubbard scalar gauges (U8 proof raw Git 43184db6f5df6a99a88f01a9a1faa1fdeec764b0, SHA256 f593ff13473290424992388d96e5b42cb6dd21767a800193af3bfed5e4ff5eee). Projection kills the original doublon terms, and n_i+n_j is identically one on the support of projected NN hopping, so the same-bond density-assisted term is just proportional to the original hop. Instead use precisely distinct spectator sites, on opposite plaquette edges and more general translated three-site supports. D4 orbit counts fix every scalar cancellation. The key finite improvement is to clip *all* translated patches to the actual open rectangle, including the partial corner and edge patches, rather than importing an extensive periodic lower bound.

## Actual sources and comparisons

QMBL exact source pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16, official path data/tJ/<file>.json; all nine raw pin/current SHAs in source_receipts.json, all original records and license included. t=1, J=.4 or .2, nn_term=true, no double occupancy, sum over each undirected NN bond once. No antiperiodic, tilted, or further-neighbor transfer claimed. Current active registry comparator blob a7aee0582917da7ed8d0a8fe09d6394a7bf9459c at research-index commit 11bab39e8f7c48922f327627a08b6d26eb0a438e, prior proof FENT-CORRECTED credited to Claude and corrected exact certificate.

| Actual instance | Exact E/site lower | Active prior | Gain |
|---|---:|---:|---:|
| 4×4 O h2 J=.4 | -751799/1200000 = -.6264991666667 | -.677535 | .0510358333333 |
| 4×8 O h4 J=.4 | -1573361/2400000 = -.6555670833333 | -.686562 | .0309949166667 |
| 6×8 O h6 J=.4 | -4871063/7200000 = -.6765365277778 | -.693444 | .0169074722222 |
| 8×8 O h8 J=.4 | -549617/800000 = -.68702125 | -.696765 | .00974375 |
| 8×10 O h10 J=.4 | -1663949/2400000 = -.6933120833333 | -.698701 | .0053889166667 |
| 8×12 O h12 J=.4 | -5022043/7200000 = -.6975059722222 | -.699961 | .0024550277778 |
| 12×12 O h18 J=.4 | -849907/1200000 = -.7082558333333 | -.703196 | dominated |
| 8×8 P h14 J=.2 | -15131291/19200000 = -.7880880729167 | no current active row | first registry coverage |
| 8×8 P h8 J=.4 | no new PSD proof; numerical best -.75090659 | -.708785 | dominated |

Exact listed ED 4×4 central -.56436 is calibration only, not proof lower; gain closes ~45% of previous registry-to-ED gap. Listed 8×8 open nominal VMC -.61212; 8×8 periodic J=.2 nominal most negative -.6904 (Power-Lanczos extrapolated). No stochastic or extrapolated number is a rigorous endpoint for this proof. The J=.2 first registry coverage beats the elementary -4h/V-2J(V-h)/V lower = -1.1875; no assertion of literature priority. All nine actual source geometry and all exact fractions/storage totals in transfer.json. Register only seven candidates after audit.

## Proof

Let projected local states be hole/up/down. Define h_i = 1-n_i and K_ij=-(sum_spin c_i†c_j+c_j†c_i) projected; X_ij=4 S_i·S_j - n_i n_j. Then H=sum_NN [K + (J/4) X]. No factor of two, and X acts with diagonal (n_up-n_dn)_i(n_up-n_dn)_j - n_i n_j, and spin exchange off diagonal +2. Local site-order projected basis hopping sign = minus (-1)^(number occupied sites strictly between endpoints) since the destination site is a hole. Separate check_car.py generates each operator from literal spin-interleaved creation/annihilation signs including four-operator spin exchange, checks every entry of 837 matrices (31 clipped local count sectors × 27 terms). All local hole counts, including empty or fully occupied patches, are considered. Each term is SU2 scalar: h_i, density products, K, X, and K or X times commuting spectator-hole projectors on distinct sites. Thus for fixed local hole count, minimum over all spin sectors equals minimum in the smallest nonnegative S_z (0 for even electron count, 1/2 for odd); every irrep has a weight there. There is no forced local spin-balance assumption. Each patch operator is even CAR; fermionic mode reordering groups the patch modes and the remainder via a unitary, so any local PSD inequality holds on the full Hilbert space, including entangled states and global fixed spin populations.

Each 3×3 parent patch has 12 NN bonds. Construct B_A on exact clipped subset A by deleting each term if *any* of its support sites is outside the actual lattice:
B_A = sum_NN_in_A (K + (J/4)X) + sum_g w_g G_g|_A - mu sum_i∈A h_i.
All weights and mu rational with denominator q=100000; certified_*.json stores exact signed integer numerators and all cut integers c_shape. The 25 scalar gauge directions are enumerated in screen.py: nine pair K/X/HH contrasts on (0,1),(1,1),(0,2), two site hole shell contrasts, two opposite-edge spectator sums on each elementary 2×2 square, and twelve K/X times single spectator-hole shape contrasts. For a spectator triple, form D4 classes of marked support (active undirected edge plus distinct spectator) up to translation and separate the absolute-placement D4 orbits; coefficient = count of counterpart orbit / gcd, with opposite sign, so the total per marked relative geometry is zero. Opposite-edge sum is the two spectators on the disjoint edge; signed + if active edge touches center site4, - otherwise. ALL gauges individually cancel, rather than trusting symmetry of a state. certify.py explicitly sums each exact keyed physical support, including the active marked edge and spectator, on every actual geometry; also verifies complete D4 invariance by checking generators. An ordinary local pair with fixed displacement appears only in allowable translations; clipping can delete whole support terms but cannot change the cancellation for any support that actually exists.

For an L×M open rectangle, include translation starts x=-2,...,L-1 and y=-2,...,M-1, restricting each 3×3 patch by its intersection with the rectangle. Every actual NN bond has exactly six occurrences; each actual site exactly nine; all gauge sums zero. Every nonempty intersection is a rectangle congruent by D4 to the corresponding chosen representative. The counts for sorted dimensions are
C11=4,C12=8,C22=4,C13=C23=2(L+M-4),C33=(L-2)(M-2).
For periodic 8×8 all 64 patches are full; no repeated sites or bonds within any patch. Exact census independent of formula in transfer.py. Thus sum_A B_A = 6H - 9 mu H_holes, where H_holes is total hole number. In each of 31 sector matrices for open shape and 10 for periodic J=.2, explicit integer PSD proves q B_A - c_shape I positive definite. Local scalar cuts are common to all counts, so sector probabilities or correlated hole distributions need not be known. Sum yields E/V >= (Σ_shape C_shape c_shape + 9 μ_num h_total)/(6 V q), exact Fraction, for all states in the actual fixed-hole sector. No external finite-volume/TDL limit. Both selected candidates have reserve r=0; unsuccessful numerical reserve screens do not enter proof.

PSD replay: untrusted floating Cholesky only proposes integer R. Verify exactly A*S²=RR^T+D; if D not strictly diagonally dominant, repeat for exact D and verify D*S2²=R2R2^T+D2 with strictly positive row dominance. For exact binary64 Gram, every integer row squared norm <2^53, hence each product, any partial sum and total dot product magnitude <2^53 by Cauchy. Integers are exactly represented, including FMA; roundtrip and overflow checks fail closed. Integer row sums and residual arithmetic bounded below int64 overflow. Positive strict diagonal dominance of symmetric D or D2 and exact Gram decomposition imply PSD; no floating eigenvalue or guessed error allowance accepted. All sector counts, min integer DD margins (open100, P02 1451638) and exact source terms replayed. The floating optimizer is only used to choose rational weights/cuts; --verify reads frozen integer values directly.

## Replay

Python3 + NumPy/SciPy, ordinary CPU binary64 BLAS, no GPU or network. From this directory:
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B check_car.py
python -B certify.py open --verify
python -B certify.py P02 --verify
python -B transfer.py --verify
sha256sum -c SHA256SUMS
```
All checks require normal Python (fail closed under -O). No optimizer needed. Original Cholesky proposals reproduced exact integer constraints, and cold read-only replay records included. Independent reviewer should confirm D4 support/embedding and literal CAR signs separately.

## Negative screens and ablation

At fixed h/V=1/8, J=.4 periodic, 13 directions (pair+site+two opposite-edge) best numerical -.751411123 and 25 full directions -.750906594; both worse than active -.708785. Do not register. Same J and density, direct clipped O8×8 proposal with only pair/site directions gave -.693215894 versus full -.686759132; a gain .00645676 from new spectator-conditioned terms, with neither numerical result treated as certified. Full periodic seed on clipped O8×8 was -.691685328, showing boundary optimization matters. Focused open12×12 warm screen plateaued -.708027288 (exact frozen transfer -.708255833), too weak against -.703196. All candidate JSONs and logs retained. Proof applicable only actual geometries stated; no P→O or O→P shortcut; no claims on unsupported couplings or more general geometry.
