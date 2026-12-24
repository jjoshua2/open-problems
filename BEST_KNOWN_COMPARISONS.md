# External lower-bound frontier audit (2026-12-24)

Companion to [CERTIFIED_LOWER_BOUNDS.md](CERTIFIED_LOWER_BOUNDS.md). Aim: match and, where feasible, beat the strongest *applicable* external lower bound, not just our previous number. This is a living, non-exhaustive literature audit. A numerical relaxation result, a rigorous roundoff-controlled witness, a fully exact witness and a variational/Monte Carlo upper bound are distinct. Do not replace a reproduced rigorous bound with an unverified target simply because the latter is higher. Compare identical Hamiltonians, particle/spin sectors, units, boundaries and finite sizes. An infinite-lattice result only transfers with a finite covering proof.

| Family / instance | Original registry lower (physical S·S/site or t/site) | External target | State / next step |
|---|---:|---:|---|
| Pyrochlore, six primitive periodic cells | −0.5719818376 or −0.5619986993 | −0.5303575149 | [LTS #333166](https://github.com/lefttosolve2/open-math-agents/pull/333166): exact lower replay and finite transfer passed; attributed replacement in registry. Scalar coefficient rescaling screen showed no meaningful gain. [Kránitz/Penc paper](https://arxiv.org/abs/2601.07800) gives a weaker −0.549832 in thermodynamic convention. |
| Triangular, seven periodic nearest-neighbor cells | −0.57664 | −0.5713995412 | [LTS #334943](https://github.com/lefttosolve2/open-math-agents/pull/334943) provisional external witness. Exact finite covering/overlap cancellation and all six full lower-checker blocks passed; added seven attributed finite rows to registry. |
| Kagome, ten periodic cells | −0.452916 | −0.449032265 claimed; exact −0.4490322241666667 | [LTS #344906](https://github.com/lefttosolve2/open-math-agents/pull/344906) is a stronger provisional lower certificate, independently replayed all 18 PSD and 11,965 class checks. Exact transfer to all ten registry finite geometries passed; attributed rows added. Our exact result exceeds the published −0.454976 threshold from [Misguich & Bernu, note 29](https://arxiv.org/pdf/cond-mat/0407277) (divide their H=2ΣS·S by two), but is dominated by this open claim. |
| Shuriken | −0.458504 | not established | Literature comparison pending: do not confuse extrapolated energy estimate with rigorous floor. |
| Triangular J1–J2=0.125 | −0.53498 | not established | Triangular J2=0 witness does not automatically apply at 0.125. |
| 8×8 Hubbard U/t=8, N↑=N↓=28 | −0.958592083333 | −0.848365 independently reproduced #346726 lower; −0.6873 filed #349888 upper (reported raw −0.68782610) | [Our #348697](https://github.com/lefttosolve2/open-math-agents/pull/348697) now independently certifies −0.844179/site, stronger than that provisional lower. Own filed upper −0.643652; new original research upper −0.69149573 (not submitted; full regeneration exceeds contract); complementary [#349888](https://github.com/lefttosolve2/open-math-agents/pull/349888) same-sector upper independently reproduced −0.68782627/site (credited). Both PRs open, automatic checks passed but no human acceptance. Separate proof intersection [−0.844179,−0.68782627]; new compact combined replay [−0.844222,−0.68782524] fits file/CPU limits on cloud, not submitted. Numerical QMBL variational −0.7532 is not a rigorous deterministic upper. |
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

* [3D uniform gas, r_s=1](https://lefttosolve.com/physics/p/ground-state-energy-of-the-three-dimensional-uniform-electro-p-0124): updated #350635 claims [0.50095,0.61619] in the thermodynamic limit, credits our #352629 overlap insight. Independent outward replay confirms 0.50094; upper not audited. New original charge-mixture refinement certifies 0.50111 (see latest proof below). [Attributed finite adaptation](https://github.com/jjoshua2/open-problems/tree/354616b1f518b75fcb74be91ced251b8e055f3c4/research/certified-heg3d-revised-multimode) tightened 58 existing QMBL floors; the four remaining N246 cases are now solved by the credited follow-up below. Weighted mode-price variant gave 0/11 additional gains with matched controls. Next try genuinely stronger lower or complementary variational upper proof; avoid repeating the completed work.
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

[HEG3D revised multimode package](https://github.com/jjoshua2/open-problems/tree/354616b1f518b75fcb74be91ced251b8e055f3c4/research/certified-heg3d-revised-multimode) credits detochenko's current #350635 source witness and includes the independent continuum proof, 58 finite improved bounds, exact replay scripts, 10 tested misses, and four then-untested large instances, and a valid but numerically negative weighted-price extension. This supersedes the earlier .46274-versus-.46432 frontier comparison as a live target; earlier contributions remain documented as historical progress.

### Credited complementary 8×8 Hubbard enclosure (Dec 24)

[Full audit and standalone combined proof](https://github.com/jjoshua2/open-problems/tree/7273375c41b63c12c782d71f1fc6fdb11028455a/research/certified-hubbard-complementary-upper) pins raidwaleed #349888 and preserves source Apache-2.0 notices. One-core replay: −0.68782627/site as attributed upper, 297.98 seconds, positive exact norm denominator and 16× radius sensitivity. Root independently checked 128 torus bonds, all 576 local terms and 36 exact small Fock contractions; exact quotient verified. Combining with our strongest separate −0.844179 lower gives width 0.15635273/site. A new compact orbit-encoding/affine-cone repair of the lower allows a single-file joint proof [−0.844222,−0.68782524], width 0.15639676 (22.0% narrower than our filed interval). Full replay 440.98 seconds, peak 1,125,236 KiB, 486406 byte run.py; conservative claim [−0.84423,−0.68782]. Same Hamiltonian; no assertion that the upper is ours, no official joint submission, no promise of passing CI on different hardware. Stronger standalone lower and both original PRs preserved. No gain from un-repaired compression; do not rerun that negative experiment.

[Four completed N246 finite transfers](https://github.com/jjoshua2/open-problems/tree/031447935ee2e1e68e158b20e5533de7c2616693/research/certified-heg3d-revised-n246): .508354, −.114645, −.071369, −.040338 Ha/e at rs 1,5,10,20. All four improved. The optimized shared traversal finished in 91.3s; fixed selected-parameter replay 87.4s, exact independent norm/geometry checks. Revised attributed work now improves 62 of all 72 tested finite SC/Gamma prior certificates. No gaps remain in this set.

### New original Hubbard torus-optimized upper (Dec 24)

[Proof, code, independent saved-state replay](https://github.com/jjoshua2/open-problems/tree/9602b3dc6dbb7b002f0a5a327ff9fe90eadc800c/research/certified-hubbard-mps-torus-original): periodic torus one-site and χ1280 two-site sweeps improve the credited raidwaleed trial, giving a rigorously outward upper of −0.69149573/site, gain 0.00366946/site over attributed −0.68782627. Root exactly reproduced the selected four-vector quotient in 159.29s from saved state; norm positive, 16× error radii. Together with our original separately certified lower −0.844179, the current internal enclosure width is 0.15268327/site (not a submitted joint interval). Full regeneration ~722 s cloud exceeds LTS 600s checker limit, and new standalone forward-only candidate independently regenerated within contract (below). No re-labeling of the original attributed state; genuine change is explicit torus optimization. Strongest existing QMBL numerical variational −0.7532 remains lower; this does not improve that stochastic record. Actual tensors archived privately with checksum; pinned source and logs reproducible from scratch.

### Original positive solid-ball mixture for thermodynamic HEG

[Proof, standalone witness and negative screens](https://github.com/jjoshua2/open-problems/tree/923e04535ad1c6cf74b92642407b6670c35cf56d/research/certified-heg3d-ball-mixture): using rational positive ball mixture to change the Coulomb splitting, signed Fourier primitive and rigorous interval bounds, the original refinement certifies 0.50111 Ha/e, above detochenko's current provisional 0.50095 (explicit attribution to underlying multimode CAR theorem/witness). Computed outward lower 0.5011136122698033, exact lower 50111/100000 and unchanged problem-given upper 1617/2500. Fresh standalone one-CPU, 2 GiB cap, 600-second timeout replay passed in 338.151s with RSS 398260 KiB; root replayed 205 exact rational Fourier/derivative controls, claim comparison exact. Gaussian mixtures, single ball and shell-discretization negatives archived. No actual finite-cell ball-mixture proof yet: do not copy thermodynamic floor to QMBL. No official acceptance at writing.

[Forward-only standalone Hubbard upper certificate](https://github.com/jjoshua2/open-problems/tree/f8cea408249683f838013ef4e04d4e8736d443e2/research/certified-hubbard-mps-forward-standalone): full periodic torus one-site and χ1280 forward two-site sweep, credited baseline/certifier, fresh exact replay −0.69104015/site with 16× error radii. Conservative upper claim −0.69103; elementary starter lower −1.58211 for independent one-sided submission, separate original stronger lower −0.844179 unchanged. Fresh one-CPU replay exit0, 525.382s and 1,673,580 KiB peak RSS, 47,997-byte single checker. Root upstream evidence format and exact claim comparison passed, actual CI review pending. Strongest four-vector result remains −0.69149573 (saved-state proof, longer regeneration).

### Dec 24 afternoon: original finite positive charge-mixture transfer

[Archive 6c72bd4](https://github.com/jjoshua2/open-problems/tree/6c72bd4a883a767040b423e0ad27c4cb342c2a7f/research/certified-heg3d-ball-mixture-finite): 34 of 37 existing finite HEG3D lower bounds improved, including N=14 rs=.1 from 105.981053 to 106.016600 Ha/e and N=246 rs=5 from −0.114645 to −0.111246. All selected fixed witnesses independently replayed. Three misses retained. Underlying detochenko CAR credited; original finite Ewald treatment and rational solid-ball mixture. Separate infinite lower-bound submission [LTS #352629](https://github.com/lefttosolve2/open-math-agents/pull/352629) claims 0.50111 Ha/e; [LTS #355714](https://github.com/lefttosolve2/open-math-agents/pull/355714) claims independent Hubbard upper −0.69103/site. Both pending review; stronger archived Hubbard upper −0.69149573 remains available offline. No accepted QMBL lower-bound category.

### Dec 24 afternoon: original ext36 Hubbard lower bound

[Full certificate caee0ea](https://github.com/jjoshua2/open-problems/tree/caee0ea1c6ccc347e91a1aa6b091cda4b780b965/research/certified-hubbard-pqg-ext36) independently verified: −0.841468/site vs previous original −0.844179 and previous attributed −0.848365. New two-hop axial local moment operators; matched warm ext28 continuation negative. With strongest internally archived upper −0.69149573 the rigorous interval has width 0.14997227/site. No QMBL upper record (official variational lower energy is stronger than this trial upper); standalone LTS package pending.

### Dec 24 afternoon: finite HEG3D remaining equal-spin transfer and compact Hubbard submission

[Archive c9ff15b](https://github.com/jjoshua2/open-problems/tree/c9ff15b0197e3b007955052c4e6c4b9ecb8d575d/research/certified-heg3d-ball-mixture-remaining): all 18 additional equal-spin SC cases tightened, total 52/55 across seven sizes. Tightening the exact CAR mode normalization safely rescued N114 rs=1. Each fixed witness independently replayed the identical outward floor. The existing Hubbard lower [LTS #348697](https://github.com/lefttosolve2/open-math-agents/pull/348697) now claims −0.84157/site at head 09566e232ff5b3d761a237ce7f1f34167e1d10e9, preserving its former upper. Compact certificate independently replayed twice, archive [proof and tests](https://github.com/jjoshua2/open-problems/tree/131b133dec228e5499d0199bac84d07cf5311f8f/research/certified-hubbard-pqg-ext36-compact). Full stronger lower −0.841468 is registered separately; LTS independent review pending.

### Dec 24: polarized compact charge-mixture transfer

[Archive c7106da](https://github.com/jjoshua2/open-problems/tree/c7106da24055df633192327378553a1b497ca441/research/certified-heg3d-ball-mixture-polarized), 13/17 fully polarized existing floors tightened and independently replayed; four misses retained. With the 52 of 55 equal-spin wins, 65/72 cubic SC/Gamma entries have a stronger original compact-smearing certificate. Followup evaluates the original misses and alternate orbital stretch separately, with no silent replacement of archived proofs.

### Dec 24: completion of the equal-spin gas transfer

[Archive b56d64e](https://github.com/jjoshua2/open-problems/tree/b56d64e6665fcbe815dcfaebf1830fdb41af9e76/research/certified-heg3d-ball-mixture-misses) reproduces strict original improvements to all three prior equal-spin misses; now 55/55 equal-spin SC/Gamma rows stronger, all exact outward floors replayed. Norm scaling was tightened to roughly 4 ppm slack with an independently checked exact strict inequality. 68/72 including the 13 polarized improvements, additional polarized stretch screen separate.

### Dec 24: completed 3D compact-smearing sweep

[Three polarized rescue proofs](https://github.com/jjoshua2/open-problems/tree/99674e7a29bd0b4c54def08cb5473735145192b9/research/certified-heg3d-ball-mixture-polarized-stretch) plus [final N7 rs=5 unsuccessful control](https://github.com/jjoshua2/open-problems/tree/b2fec7d7df96eef1e6bddb8441d8fbcb9e622219/research/certified-heg3d-ball-mixture-polarized-n7-negative). The original compact charge-mixture transfer strictly tightens 71/72 existing cubic periodic Gamma problems (55/55 equal-spin; 16/17 polarized). Every improved exact floor reproduced independently; last N7 rs=5 retains its previous Gaussian lower. No phase claim or new accepted QMBL lower category.

### Dec 24: original ext36 transfer at half filling

[Archive aac5d10](https://github.com/jjoshua2/open-problems/tree/aac5d10661094d1b5a96f489ffe62b73dea0ee41/research/certified-hubbard-pqg-ext36-half) independently reproduced three direct exact 8×8 Hubbard floors U=2/4/6 (−1.179705/−0.890960/−0.695931), improving the preceding coupling-derived floors by 0.147899/0.182140/0.122665 t/site. SU(2) and selective PH give four exact transfers to existing attractive U−2/−4 instances. Seven entries tightened, no new distinct rows, no variational upper claim. 6×6/4×4 followup planned separately.

### Dec 24: original compact Coulomb proof transferred to 2D

[Archive 6b545c8](https://github.com/jjoshua2/open-problems/tree/6b545c8acf8534715aef20e976ab7b3829a7fe43/research/certified-heg2d-compact-projected-ball): all four selected N18 equal-spin squares strictly beat historical prior and matched Gaussian controls, root fixed-witness replay identical. New projected compact kernel generalizes; newer 3D orbital ansatz failed, old 2D-specific CAR radial witness retained. Further actual square sizes N26/N42/N58 tested separately. No accepted QMBL lower class.

### Dec 24: three smaller Hubbard and seven Bose–Hubbard stronger bounds

[Hubbard direct proof](https://github.com/jjoshua2/open-problems/tree/762ee178f89d346715adefb1d3cc3b98b98ddd74/research/certified-hubbard-pqg-ext36-small): exact independently replayed 4×4 U2 and 6×6 U6/U8 outperform prior floors. [Bose 3×3 proof](https://github.com/jjoshua2/open-problems/tree/690977f8a958d8665dde4f8facb67e5cdba273c8/research/certified-bose-hubbard-3x3): 7 existing finite bounds tightened after 2,948,990 integer row checks and analytic all-occupation tails, independently replayed. Earlier U=8.5 Bose floor retained. These are original lower proofs, not new accepted QMBL upper records.

### Dec 24: 22 larger equal-spin 2D compact-smearing improvements

[Archive 0f8b39a](https://github.com/jjoshua2/open-problems/tree/0f8b39aafd3ac7a9590e636405c8976369fc6435/research/certified-heg2d-compact-larger-square): all N26/N42/N58 official equal-spin square densities beat both historical prior and best matched Gaussian; 22/22 selected exact floor replays independently identical. Total 26/26 tested 2D. Correct finite projected Coulomb kernel transfers across sizes; 3D radial ansatz remains excluded. Further actual square and polarized cases in separate work; no official lower-bound acceptance.

## Dec 24: LTS Hubbard lower submission size repair and independent replay

The 492KB head 09566e2 was rejected by the actual 200,000-byte upstream limit (not the older local validator limit). The replacement [PR #348697](https://github.com/lefttosolve2/open-math-agents/pull/348697) head `0404a9a6932e02fe78095c5bfbe95d28d329bbf0` claims [−0.84182, −0.643652] t/site using a 73,910-byte asset-free cold checker (archive [f44653b](https://github.com/jjoshua2/open-problems/tree/f44653b2b8d7f71f2a1388818909437018184098/research/certified-hubbard-pqg-ext36-cold200k)). Two fresh one-core replays reproduced exact raw lower `-4268483717771872760371167912869/5070602400912917605986812821504`, outward −0.84181, and identical upper. First took 450.795s; independent second took 586.47s (concurrent cloud workloads), 898164 KiB peak RSS, 2GiB cap, exit 0; exact comparison passes. Source SHA256 `f7cb2c8787fea54985cfc2d5ee019cbb62e448768c609ced36a6cfb393dd00f7`. Time margin on the second replay is narrow. Upstream review pending; full stronger −0.841468 remains archived separately.

### Dec 24: exact 10×10 periodic Hubbard Fourier extension

[Proof, source, exact witness and independent replay](https://github.com/jjoshua2/open-problems/tree/8418e7a17ceb59d2a73e43867af51289e4db85f1/research/certified-hubbard-pqg-L10). Exact radical phase enclosure for tenth roots of unity, with independent symbolic phase and prior L4 regression controls. Minimal global PQG/local moment variant, 800 CPU iterations, exact raw lower `-120449655034993790290083547216707/99035203142830421991929937920000`; root replay identical. Improves existing finite lower −1.38068 by 0.164449 t/site, closing 77.7% of its gap to listed stochastic AFQMC −1.16908. No new distinct instance or upper score.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_100_P_50_2 | -1216231/1000000 | -1216231/10000 | HUB-PQG-L10 | ready; exact radical certificate |

### Dec 24: remaining equal-spin and first polarized square HEG2D certificates

[Proof, code, independent exact replay and matched controls](https://github.com/jjoshua2/open-problems/tree/d60c058eb00cd5206f0fb32f0938577f8d3635a5/research/certified-heg2d-compact-square-more). All 19 actual finite rows strictly improve historical and matched Gaussian bounds (minimum matched Gaussian gain 43 µHa/e); 13 remaining equal-spin N74/90/114 and six fully polarized N21. Seven spin/size/stretch geometry and strict CAR norm audits, all 19 root exact scalar endpoints and totals reproduced. Correct one-spin normalization, projected compact planar kernel, credited CAR theorem. This completes 39/39 equal-spin square and 6/30 polarized square, 45/69 total. No new distinct instances or accepted lower-bound category.

### Upstream automatic verification update (Dec 24, 21:57:54 UTC)

The repaired 74KB [Hubbard lower #348697](https://github.com/lefttosolve2/open-math-agents/pull/348697#issuecomment-8047598845), exact head `0404a9a6932e02fe78095c5bfbe95d28d329bbf0`, passed all automatic checks. [Hubbard upper #355714](https://github.com/lefttosolve2/open-math-agents/pull/355714#issuecomment-8046071105) and [thermodynamic HEG lower #352629](https://github.com/lefttosolve2/open-math-agents/pull/352629#issuecomment-8045998041) also passed exact-head automatic checks. All three held for human/reviewer proof sign-off; none represented as accepted or merged.

### Dec 24: actual triangular finite 2D compact Coulomb proof

[Proof, code, exact witnesses and independent rational geometry/normalization checks](https://github.com/jjoshua2/open-problems/tree/8af9c6723d8ddaf21d7ca59e75df522f5f262c40/research/certified-heg2d-compact-triangular). All four actual fully polarized triangular periodic Gamma instances, N=16/91/169, strictly improve historical exact charge-smearing floor by 209–440 µHa/e. Actual reciprocal squared metric 8π/(sqrt(3)N)·(a²+b²−ab), independent explicit D6 orbit enumeration, exact CAR norm below one, projected compact kernel verified; selected fixed-witness endpoints identical. Direct all-row N16 calibration matched the symmetry-accelerated floor. Retains attributed CAR theorem and earlier 2D radial witness. Historical comparison only; no matched triangular Gaussian CAR comparison, no phase claim, no new distinct instance/accepted lower category.

### Dec 24: 10×10 half-filled Hubbard exact coupling transfer

[Proof, source, selected full witnesses and independent replay](https://github.com/jjoshua2/open-problems/tree/28186a77e92053013456e936fa45e42fcaa348bf/research/certified-hubbard-pqg-L10-couplings). Warm numerical proposal transfer U2→4→6→8, rebuilding exact affine constraints at each coupling; exact lower verification independent of optimizer. All three original finite scores reproduced byte-for-byte by root, closing 71–81% of old gaps to listed AFQMC stochastic estimates; the U2 original separately archived. No claim of upper score or accepted QMBL lower class. Selected witnesses reconstruct from parts; original manifest also inventories intermediate restart data retained by research lane.

### Dec 24: first primitive BCC and FCC finite HEG3D lower certificates

[Proof, code, exact metadata/geometry and selected replay](https://github.com/jjoshua2/open-problems/tree/cc5be1058e3d47a21ebc8f3399a67d5ed874f9ea/research/certified-heg3d-compact-bcc-fcc). Twelve previously unregistered finite QMBL rows: eleven fully polarized BCC27 rs=.2–90, one equal-spin FCC54 rs=2. Exact reciprocal parity (BCC even sum, FCC same parity), primitive volume and spin norm audits passed; every selected floor replayed identically, and strictly beats the independent rigorous elementary kinetic minus 0.9/rs lower bound. BCC27 rs≥30 uniform-ball charge outperformed the tested compact mixtures and rescued all low-density rows. No comparison to a preexisting external record, no matched Gaussian noncubic control, no phase claim. Twelve new distinct instances, no accepted QMBL lower category.

### Dec 24: 21 more fully polarized 2D square finite bounds

[Proof, code, independent exact replay and matched controls](https://github.com/jjoshua2/open-problems/tree/57ded812153f57323adae4d6fb89ef6c35bbf074/research/certified-heg2d-compact-polarized-remaining). N37 6/6, N57 5/6, N69 6/6, N113 sparse 4/6. Twenty-one improved historical floors and matched Gaussian controls, root independently reproduced all exact endpoints and metadata. Broad 610s screen timeout preserved, then sparse N113 comparison completed. Three historical stronger cases retained pending separate rescue. This stage completed all 69 actual square screens and tightened 66/69, no new distinct instances or accepted lower category.

### Dec 24: all three final 2D square misses rescued

[Proof, code, original 700-digit independent replay and scaled Horner checks](https://github.com/jjoshua2/open-problems/tree/c0b8c295c132df50b237612ae0d8f078951a2194/research/certified-heg2d-compact-square-rescue). N113 rs5 and rs75, N57 rs75 all beat historical floor and matched Gaussian controls. All three root replays with original unscaled checker identical; actual paired CAR normalization independently strictly below one (margin ~2e−9). Finer orbital stretch and rational norm plus scaled argument fixed-point Hankel evaluation; no unsupported timing ratio because b-grid also changed. All **69/69 actual square rows** and **4/4 triangular rows** tightened against historical proofs. Older negative controls remain archived; no accepted lower category.

### Dec 24: doped periodic 10×10 Hubbard 40+40

[Proof, source, selected full witnesses and independent exact replays](https://github.com/jjoshua2/open-problems/tree/93c3fe2120b81765e2fe91dbe59d2f557c76236f/research/certified-hubbard-pqg-L10-doped). Actual U4 sector 40+40, exact official source blob ee254d136d4715ecbf8b99d0f8d973320ffa7cbd. Minimal PQG −1.183559/site improves preceding −1.338263; added local ext12 moments tighten to −1.159653/site, +0.178610 total and 79.15% of old gap to listed variational −1.11260534702. Both exact raw Fractions independently reproduced byte-for-byte; minimal and ext12 selected full witnesses retained, no upper-score or exact ground-state claim. Same instance, no new distinct count.
