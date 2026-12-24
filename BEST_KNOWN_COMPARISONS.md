# External lower-bound frontier audit (2026-12-24)

Companion to [CERTIFIED_LOWER_BOUNDS.md](CERTIFIED_LOWER_BOUNDS.md). Aim: match and, where feasible, beat the strongest *applicable* external lower bound, not just our previous number. This is a living, non-exhaustive literature audit. A numerical relaxation result, a rigorous roundoff-controlled witness, a fully exact witness and a variational/Monte Carlo upper bound are distinct. Do not replace a reproduced rigorous bound with an unverified target simply because the latter is higher. Compare identical Hamiltonians, particle/spin sectors, units, boundaries and finite sizes. An infinite-lattice result only transfers with a finite covering proof.

| Family / instance | Original registry lower (physical S·S/site or t/site) | External target | State / next step |
|---|---:|---:|---|
| Pyrochlore, six primitive periodic cells | −0.5719818376 or −0.5619986993 | −0.5303575149 | [LTS #333166](https://github.com/lefttosolve2/open-math-agents/pull/333166): exact lower replay and finite transfer passed; attributed replacement in registry. Scalar coefficient rescaling screen showed no meaningful gain. [Kránitz/Penc paper](https://arxiv.org/abs/2601.07800) gives a weaker −0.549832 in thermodynamic convention. |
| Triangular, seven periodic nearest-neighbor cells | −0.57664 | −0.5713995412 | [LTS #334943](https://github.com/lefttosolve2/open-math-agents/pull/334943) provisional external witness. Exact finite covering/overlap cancellation and all six full lower-checker blocks passed; added seven attributed finite rows to registry. |
| Kagome, ten periodic cells | −0.452916 | −0.449032265 claimed; exact −0.4490322241666667 | [LTS #344906](https://github.com/lefttosolve2/open-math-agents/pull/344906) is a stronger provisional lower certificate, independently replayed all 18 PSD and 11,965 class checks. Exact transfer to all ten registry finite geometries passed; attributed rows added. Our exact result exceeds the published −0.454976 threshold from [Misguich & Bernu, note 29](https://arxiv.org/pdf/cond-mat/0407277) (divide their H=2ΣS·S by two), but is dominated by this open claim. |
| Shuriken | −0.458504 | not established | Literature comparison pending: do not confuse extrapolated energy estimate with rigorous floor. |
| Triangular J1–J2=0.125 | −0.53498 | not established | Triangular J2=0 witness does not automatically apply at 0.125. |
| 8×8 Hubbard U/t=8, N↑=N↓=28 | −0.958592083333 | −0.848365 independently reproduced #346726 lower; −0.6873 filed #349888 upper (reported raw −0.68782610) | [Our #348697](https://github.com/lefttosolve2/open-math-agents/pull/348697) now independently certifies −0.844179/site, stronger than that provisional lower. Own upper −0.643652; complementary [#349888](https://github.com/lefttosolve2/open-math-agents/pull/349888) same-sector upper independently reproduced −0.68782627/site (credited). Both PRs open, automatic checks passed but no human acceptance. Separate proof intersection [−0.844179,−0.68782627]; new compact combined replay [−0.844222,−0.68782524] fits file/CPU limits on cloud, not submitted. Numerical QMBL variational −0.7532 is not a rigorous deterministic upper. |
| t-J 64 sites, h=8, J=.4 | −0.745801153846 | not established | Search applicable rigorous finite bounds and optimize weighted cluster dual, not numerical VMC. |
| 100-site J1-J2 chain, five couplings | registry CG / exact MAG | not established | [Wang et al.](https://arxiv.org/html/2604.01555v1) table 4 studies N=40, not N=100; don't import numbers. Compare coarse-graining witnesses and finite contract. |
| Shastry–Sutherland, Holstein, quantum dots, STO-3G atoms and remaining Hubbard densities | see registry | not established | Source comparison still pending; quantum dots and atom entries already near their corresponding upper values, as recorded by original contributors. Holstein and CG estimates use floating point with error allowances, not all-integer verification. |

## Direct same-size J1–J2 frontiers (10×10 periodic, J1=1)

[Wang, Jansen, Frérot, Renou, Magron, Acín, arXiv:2604.01555v1, Eq. 17 / Table 10](https://arxiv.org/html/2604.01555v1) reports stronger numerical SDP lower values for eight matching size/coupling combinations. Their code is [QMBCertify](https://github.com/wangjie212/QMBCertify). Their run used 32 cores, 1 TB RAM, and MOSEK. These are targets to reproduce with conservative roundoff/dual feasibility checking, not presently imported exact proof values. No transfer to different L without verifying that relaxation or a valid local identity.

| J2 | Our exact cluster | External numerical SDP | Gain needed |
|---:|---:|---:|---:|
| .2 | −.620065 | −.599399 | .020666 |
| .4 | −.551301 | −.534018 | .017283 |
| .45 | −.540116 | −.521091 | .019025 |
| .5 | −.528931 | −.510813 | .018118 |
| .55 | −.523978 | −.504854 | .019124 |
| .6 | −.526311 | −.505984 | .020327 |
| .8 | −.627654 | −.593420 | .034234 |
| 1 | −.768701 | −.717637 | .051064 |

Suggested cheap route toward these targets: exploit translation-invariant small-range Pauli-monomial moment matrices, solve a reduced dual on CPU and export an explicitly feasible rational or outward-rounded PSD witness. Validate against known exact small spin systems, then expand basis and test the largest gap case (J2=1) first. Reuse across larger cells only where every term of the identity is verified on their actual periodic geometry. The corresponding Eq. 16/Table 8 square nearest-neighbor model has additional useful finite-size targets, not J1–J2 rows with nonzero J2.

## New LeftToSolve frontier opportunities (Dec 24)

* [3D uniform gas, r_s=1](https://lefttosolve.com/physics/p/ground-state-energy-of-the-three-dimensional-uniform-electro-p-0124): updated #350635 claims [0.50095,0.61619] in the thermodynamic limit, credits our #352629 overlap insight. Independent outward replay confirms 0.50094; upper not audited. [Attributed finite adaptation](https://github.com/jjoshua2/open-problems/tree/354616b1f518b75fcb74be91ced251b8e055f3c4/research/certified-heg3d-revised-multimode) tightens 58 existing QMBL floors; 4 N246 cases untested. Weighted mode-price variant gave 0/11 additional gains with matched controls. Next try genuinely stronger lower or complementary variational upper proof; avoid repeating the completed work.
* [Shastry–Sutherland dimer phase boundary](https://lefttosolve.com/physics/p/shastry-sutherland-dimer-phase-boundary): #324850 provisional [0.65227935,0.6799099]; #345672 is weaker [0.5,0.702]. A fixed-coupling ground-energy lower bound is not by itself a phase-boundary certificate. The independent [seven-weight and 14-pair-gauge CPU screens](https://github.com/jjoshua2/open-problems/tree/d5239ac9dbfb8e143f63e6a731c769ffea2bbdb8/research/lts-shastry-sutherland-screen) did not establish positivity at g=.65228. More expressive spin-scalar cancellation or larger-patch PSD is needed.
* Current Dot submissions #348697, #348678, and #352629 passed automatic checks at their exact current heads; human review pending. Thermal competitor #351723 claims [−0.8223,−0.69257], not officially accepted. Prefer independently verified, credited improvements over dominated duplicates. Other physics tasks may need different techniques; no assertion that every task was computationally attempted.

## Original square-lattice finite addition

The independently replayed [SQ16-4S certificate](https://github.com/jjoshua2/open-problems/tree/0a7cc71ef2cd6a7960ba6d41222a9a97f414d8c5/research/certified-square-spin-multispin) proves −0.7035229167 physical S·S/site for the finite nearest-neighbor square torus and transfers via finite tiling to open square cells. This is stronger than the elementary −0.75 (and applies to 51 new registered geometries, three with stronger open-star alternatives). It remains weaker than published numerical finite-size [Wang et al. Table 8](https://arxiv.org/html/2604.01555v1) values, e.g. −0.674768 on 10×10 P. The stronger provisional thermodynamic result [LTS #344543](https://github.com/lefttosolve2/open-math-agents/pull/344543) relies on reflection positivity on large tori and an anticommuting path limit; cannot generally be imported as finite without an explicit certified size-dependent analysis. Continue original multispin gauge expansion and exact finite relevance checks.


## New original HEG lower certificates

[LeftToSolve #352629](https://github.com/lefttosolve2/open-math-agents/pull/352629) certifies thermodynamic r_s=1 lower .46432 Ha/e, improving the provisional .46274 competitor floor; independent upstream review pending. The upper .6468 is the granted HF bound, not a new upper improvement. The distinct [finite-grid transfer](https://github.com/jjoshua2/open-problems/tree/65d457c3fc7aae0d7c848b03720d256b468d7796/research/certified-heg3d-finite-overlap) gives 26 independently replayed finite lower bounds for official QMBL systems, all better than the elementary finite bound; no assertion that no stronger published bound exists. N14, r_s=1: .47778 versus elementary .220913; N246, r_s=1: .47208 versus .213718. These are full-Hilbert-space lower bounds and do not depend on Monte Carlo.

Original square Heisenberg v2: [−0.702154375/site](https://github.com/jjoshua2/open-problems/tree/c9c74f157211ccd1aa33254f9fc33f28f6289041/research/certified-square-spin-v2), strengthened 48 cases. Still not at larger numerical SDP frontier.


## Attributed independent frontier audit (Dec 24)

* [Hubbard 8×8 fixed 28+28](https://github.com/jjoshua2/open-problems/tree/89ad69fad3462bfe15ac692e0f2b94c0c22416e0/research/certified-hubbard-external-346726): replayed the provisional #346726 lower at −0.848365/site, certified independently with exact integer Gram residual and rational Fourier arithmetic. No extrapolation or claim of original credit. Our original transferable −0.958592 remains useful on other geometries.
* [Square Heisenberg folded #277352](https://github.com/jjoshua2/open-problems/tree/008456c70624ce991145b2df282935f2a0f03fb9/research/certified-square-external-folded): exact lower −0.6766030282536409 and −0.6758453071498685 S·S/site on 12P and 16P, respectively. Numerical finite-size values from Wang et al. remain stronger but not independently rigorous here. Newer LTS proof #344543 cannot simply be folded to these dimensions; its predecessor reflection/wave construction requires L≥144 divisible by 24. Shastry mixture remains conditional on dimer witness.


[Original polarized finite HEG extension](https://github.com/jjoshua2/open-problems/tree/fcfd8ca02ae49192dc012a063bd98a66e2e985c4/research/certified-heg3d-polarized-overlap): 17 of 22 official fully polarized SC Gamma rows exceed the finite elementary lower, including all three sizes at r_s=1,2,5,10 and small gains up to r_s=50. This is a verified original extension, not proof of globally optimal floor. The broader split is also worth testing on previously excluded equal-spin low-density rows.


[Broader credited square and Shastry transfer](https://github.com/jjoshua2/open-problems/tree/045e4d9dddd41d0e70793baf745125f21604e92e/research/certified-spin-external-transfer-v2): 48 of 51 exact original square v2 entries strengthened, including 25 P and 23 O. L≥24 bound −0.6757536955333511/site derives from verified finite geometry conditions; 6≤L≤22 folded individually. The dimer positivity check at 0.65227935 passed all eight PSD blocks independently, so 12P and 16P Shastry at J=.7 now have certified attributed floors −0.40728793630023213 and −0.40725177735664136, respectively. Both stronger than original −0.408135. These are not claims about the exact phase boundary or the globally strongest lower bounds.


[Original equal-spin wider Gaussian split](https://github.com/jjoshua2/open-problems/tree/0a18e77ba48757757eec53f3114a3c002075901f/research/certified-heg3d-equal-broad): 29 of 39 additional official low-density targets have stronger certified elementary-baseline lower bounds; 26+17+29=72 original finite HEG certificates, spanning high density to r_s=50 in the separate polarized cases. [Optimized matching negative](https://github.com/jjoshua2/open-problems/tree/ca125a6aa712b4672ba722a700f785a0877fbfb0/research/certified-heg3d-optpair-negative): 0/9 improvements over strongest prior floors; no extra rows. No claim that these are the globally strongest available lower bounds.


[Original 12-operator Hubbard PQG extension](https://github.com/jjoshua2/open-problems/tree/41e62e7489b1cd65b8c092f6e837fc9681e08742/research/certified-hubbard-pqg-extension): exact −0.847275/site on the same 8×8 fixed sector, improving the independently reproduced external #346726 −0.848365 lower by .00109/site. Stronger than known provisional competitor lower, not a global optimum or official result; our rigorous upper remains weaker than the separate provisional competing upper. Both original saved witness and independently recomputed exact fraction agree. Attribution to detochenko retained.

### Newest original Hubbard extension and credited gas transfer

[Ext28 Hubbard package](https://github.com/jjoshua2/open-problems/tree/0b3df981f1fb54ab23bcd53452479e47b9729646/research/certified-hubbard-finite-broad): −0.844179/site on 8×8 28+28 proves an additional 0.003096 over ext12 and 0.004186 above reproduced external lower. Independently replayed exact witness; existing #348697 updated in place; no official record yet. The external #349888 upper was independently replayed and audited; see the credited compact joint proof below.

[HEG3D revised multimode package](https://github.com/jjoshua2/open-problems/tree/354616b1f518b75fcb74be91ced251b8e055f3c4/research/certified-heg3d-revised-multimode) credits detochenko's current #350635 source witness and includes the independent continuum proof, 58 finite improved bounds, exact replay scripts, 10 tested misses, 4 untested large instances, and a valid but numerically negative weighted-price extension. This supersedes the earlier .46274-versus-.46432 frontier comparison as a live target; earlier contributions remain documented as historical progress.

### Credited complementary 8×8 Hubbard enclosure (Dec 24)

[Full audit and standalone combined proof](https://github.com/jjoshua2/open-problems/tree/7273375c41b63c12c782d71f1fc6fdb11028455a/research/certified-hubbard-complementary-upper) pins raidwaleed #349888 and preserves source Apache-2.0 notices. One-core replay: −0.68782627/site as attributed upper, 297.98 seconds, positive exact norm denominator and 16× radius sensitivity. Root independently checked 128 torus bonds, all 576 local terms and 36 exact small Fock contractions; exact quotient verified. Combining with our strongest separate −0.844179 lower gives width 0.15635273/site. A new compact orbit-encoding/affine-cone repair of the lower allows a single-file joint proof [−0.844222,−0.68782524], width 0.15639676 (22.0% narrower than our filed interval). Full replay 440.98 seconds, peak 1,125,236 KiB, 486406 byte run.py; conservative claim [−0.84423,−0.68782]. Same Hamiltonian; no assertion that the upper is ours, no official joint submission, no promise of passing CI on different hardware. Stronger standalone lower and both original PRs preserved. No gain from un-repaired compression; do not rerun that negative experiment.
