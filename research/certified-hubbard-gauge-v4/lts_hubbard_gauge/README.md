# 8×8 repulsive Hubbard: gauge-enriched finite-cluster rigorous bound

Target `Hubbard/square_64_P_28_8`, same 8×8 torus, t=1, U=8, fixed 28 up+28 down. **Exact lower bound −771053/800000 = −0.96381625/site**. It is +0.0031166667/site relative to our previous certified weighted 3×3 bound −2320639/2400000 (−0.9669329167/site). The exact NumPy-only `cert_gauge.py` replay succeeded; no stochastic estimate or conjectural convergence used. It is not a variational upper bound and not competitive with the stronger independent pending LeftToSolve claim −0.848365/site (PR #346726). No external submission made here.

## Operator gauge construction

Keep the proven 3×3 nearest-bond weights [172124,63938]/100000, corner/edge/center onsite couplings [238882,572126,1555968]/100000, chemical potentials [53544,109636,345726]/100000. Use all 64 translates of this local 3×3 cluster. The global sum of local operators, before additional gauges, equals 6H − m N where m=4 μ_corner+4 μ_edge+μ_center. The following operators have exactly zero sum under cluster translation, so do not change this identity.

Three D4-invariant pair patterns g_(i,j) on local coordinates (i<j):

- displacement class (0,1): weight +2 on 4 center→edge bonds; −1 on 8 perimeter bonds;
- class (1,1): +1 on 4 center→corner pairs; −1 on 4 edge→edge diagonal pairs;
- class (0,2): −2 on 2 opposite edge centers; +1 on 4 corner→corner pairs of length 2.

For each class add g times each of the symmetric pair operators n_i n_j, 4 S_i·S_j, −Σσ(c†_iσ c_jσ+h.c.), and pair transfer P_i†P_j+h.c. with P_i=c_(i↓)c_(i↑). The nearest hopping gauge is omitted (already dependent on the original bond weights). Each operator is spin SU(2) invariant and conserves total particle count. Integer gauge weights in units of 1/100000:

|Operator / class| (0,1) | (1,1) | (0,2) |
|:---|---:|---:|---:|
| n_i n_j | -4808 | 16277 | -11408 |
| 4 S_i·S_j | 2401 | -1949 | -1233 |
| hopping | 0 | 4383 | -427 |
| pair transfer | 9491 | 20763 | 7642 |

The checker uses exact physical torus pair counters for each class to prove every translated gauge sum is zero (not only that the sum of one cluster's coefficients vanishes). Each local operator is the same on any occurrence of a physical pair, so the entire gauge contribution cancels as an operator. The hopping signs count occupied same-spin orbitals between endpoints. In spin-separated order, exchange off-diagonals in 4S_i·S_j are −2 times the product of the two single-hop Fock signs (from moving the opposite-spin bilinear through the fermionic operators); pair transfer uses +1 times this product. The diagonal of 4S_i·S_j is (n_i↑−n_i↓)(n_j↑−n_j↓). These identities implement the stated spin scalar operators exactly.

## Lower proof

For each total local particle count 0 through 18, form M=100000(K−cI) with c=−1451930/100000. Integer sparse COO entries are sorted, checked for uniqueness and symmetry. By SU(2) invariance the minimal nonnegative magnetization sector contains a representative of every spin multiplet. The signed D4 spatial symmetry and spin exchange for even populations further reduce block dimensions; exact permutation conjugation, involution relations, eigenvector equations, disjoint support, and total dimension accounting certify complete coverage. The checker proves all 125 nonempty projected matrices positive by generating an integer rounded Cholesky factor R (numerical proposal only) and verifying the exact symmetric diagonal-dominant residual M0 S²−RR^T. Every binary64 dot product forming RR^T is exact under the checked squared row-norm bound <2^53; all other relevant sparse and residual arithmetic is integer with checked int64 overflow limits. A positive residual proves the local lower inequality K≥cI irrespective of numerical eigensolver convergence. This is the same checked proof structure as our prior weighted 3×3 certificate; expanded gauge operators only modify exact matrix entries.

Summing all local inequalities gives E0/64 ≥ [c+(7/8)m]/6 = −771053/800000. The chemical potential fixed-N conversion remains exact. The optimizer used only as a witness proposal `gauge_fixed.py` (initial joint optimization `gauge.py` worse, not certified). The proposed floating solution −0.96380543015/site was rounded conservatively; all actual positivity constraints are verified anew by `cert_gauge.py`. Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python cert_gauge.py` (NumPy only, no SciPy dependency for replay).

## Transfer

Because the local bound and coefficients are independent of global N, for any Lx×Ly torus with Lx,Ly≥5 the same local operator inequality transfers with density ρ=(N_up+N_down)/(Lx Ly), giving rigorous lower function E0/(Lx Ly) ≥ (c+ρm)/6. Always verify pair counts for the receiving torus. It is valid at the same hopping/interacting units and U=8, any spin sector, not claimed optimal away from ρ=7/8. The new gauge contributes a constant +0.0031166667/site lower improvement versus prior 3×3 because onsite/chemical-potential weights remain unchanged. This transfers the mathematical method, not a new approximate ground-state energy or phase determination.

## Stronger joint coefficient retune (final)

Joint optimization initialized from the feasible gauge point, with fixed independent eigensolver starts, then reoptimized bond/onsite/chemical weights and all 11 gauges. Exact rational candidate `cert_gauge_joint.py` passed all 125 PSD sectors and coverage checks. Numerators in units 1/100000 in the same order as above:

- bond weights 172406, 63797;
- U 248041,568986,1531892;
- μ -10623,176267,405418;
- density gauges 6865,-4979,-25284; spin exchange 2350,-5100,-2758; hopping 0,5105,-1553; pair transfer 25750,35913,11076;
- c=-1509650/100000.

**Final bound −2300621/2400000 = −0.958592083333/site**, a gain of 10009/1200000 = 0.008340833333/site over prior certified 3×3. Floating proposal from `joint0.json` and conservative rounding were independently validated by NumPy-only replay (`cert_gauge_joint.log`). Local operator sum, symmetry proof, and projection check exactly as above; changed weights satisfy exact coverage identities by construction and recheck. In the joint certificate the density-dependent line has different slope than the previous and fixed gauge line. `transfer_joint.py` verifies exact P and PA signed pair cancellation (local phase −1 across antiperiodic seam removes hopping twist; pair and spin/density terms invariant) separately for all audited receiving geometries; takes the maximum of the two certified gauge lines and compares with prior exact certificates. 51 confirmed rows, 50 strictly improved; 47 winners joint and 3 fixed. For half-filled rows the joint line yields **−55207/75000 = −0.736093333333/site**, improvement +0.02283/site. Same-density 7/8 larger lattices inherit the exact 8×8 lower numerics. Full CSV `transfer_joint_all.csv` and improved rows `transfer_joint_improved.csv` retain instance source URLs and blob SHAs. These remain lower-bound contributions, not new VMC records. The one uncertain-geometry row is excluded.

The combined LTS proof is in `combined_v4/`: unchanged independently certified 1,985-term variational bilinear upper −160913/250000 plus new lower. No public writes. The competing LTS PR #349888 pending −0.6878261 upper and PR #346726 pending −0.848365 lower remain stronger. This update improves only our own previous certificate, not the pending frontier.
