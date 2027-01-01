# Certified thermodynamic-limit energy intervals

Last checked 2026-12-25 UTC. Thermodynamic ground-energy certificates are recorded separately from the [finite-instance registry](CERTIFIED_LOWER_BOUNDS.md), so infinite problems never inflate the finite-instance count. Lower bounds wait for [QMBL proposal #43](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/43); upper candidates are submitted according to §14.3–14.4, but none of these is an accepted exact ground state. Bounds are not extrapolated reference estimates.

| Actual QMBL TDL instance | Certified lower (per site) | Certified upper (per site) | Width (per site) | Listed extrapolated DMRG central | Official raw source blob |
|---|---:|---:|---:|---:|---|
| Holstein/chain_inf_f0.5_w1_g0.5 | −1496887727/2000000000 = −0.7484438635 | −7174376099/10000000000 = −0.7174376099 | 0.0310062536 | −0.71863 | babdaff406b59dc07ca50b1ea4516b3afba03e68 |
| Holstein/chain_inf_f0.5_w1_g1.5 | −733/500 = −1.466 | −1411360706151/1000000000000 = −1.411360706151 | 0.054639293849 | −1.41606 | 94c59267441136b637d87568c746ee5f707d4f2d |
| Holstein/chain_inf_f0.5_w1_g2 | −5460143/2500000 = −2.1840572 | −267621891/125000000 = −2.140975128 | 0.043082072 | −2.146283452 | 938fe870ad874f95548662c6b39d46d4c9b716e9 |

**2027-01-01 UTC · stronger g = 1.5 trial.** The [integer block trial](research/five-physics-tests/holstein/README.md) and [independent enclosure](research/five-physics-tests/holstein-peer/TRIAL.md) at [4035b2ae](https://github.com/jjoshua2/open-problems/commit/4035b2aeb1fe13dc649ba3c598ca96c173ef7866) improve the previous physical upper −347510773/250000000 = −1.390043092 (width 0.075956908) by 0.021317614151 t/site. Both methods enclose the 32,768-site trial in [−1.411360706152, −1.411360706151]. Tiling preserves the per-site value because each block has fixed charge. The lower and official raw problem blob are unchanged. The new trial is a research certificate only. It has not been submitted or accepted upstream. The older submission and its proof remain linked below.

**All-phonon lower proof:** [exact sparse first-shell tail certificates and root audit](research/certified-holstein-tdl-lower-sparse). Upper proof: [infinite coherent Fermi sea / fixed-number block product trial certificates and root audit](research/certified-holstein-tdl-upper), submitted [QMBL #65](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/65). Two independent exact arithmetic paths and fresh clean review passed, entire oscillator Hilbert space retained for lower and trial-state truncations only for upper. Earlier weaker six-site/dimer candidates, source credits and negative tests preserved. These intervals are rigorous bounds on the mathematical benchmark, not claims of phase identification. The g=1.5 and g=2 upper endpoints were strengthened by an explicitly staggered Slater/coherent state with nonlocal response; [new proof and independent audit](research/certified-holstein-tdl-cdw-upper). Prior upper proofs −1.379861020 and −2.118060947 remain preserved. g=.5 unchanged. New [weighted four-site sparse Schur certificates](research/certified-holstein-tdl-weighted-lower) further tighten g=1.5 and g=2 lower endpoints; previous exact lower floors −1.502491 and −2.198783 are retained in the earlier proof. These also give two stronger exact finite 51-site lower bounds by complementary fixed-particle block pairing. For g=1.5, the [new six-site adaptive energy-shaped all-phonon Schur proof](research/certified-holstein-tdl-adaptive-six-site) strictly improves the four-site lower −1.4774418 to −1.466, handling all electron and phonon crossings between the finite trial subspace and its infinite complement. It also tightens the finite 51-site lower to −73.641 total. The g=2 trial upper is within 0.2473% of the listed extrapolated central value, not a certified comparison to the unknown exact ground state.

## Spinful Hubbard–Holstein, half-filled thermodynamic chain

(t=1, \omega=0.25, g=0.1), unshifted density, no oscillator zero-point. Eleven actual QMBL thermodynamic instances, source blobs checked against current upstream main. Approximate bootstrap embedding values are not rigorous competitors. All lower bounds use the full oscillator Hilbert space; all upper bounds use a normalized fixed-electron-number correlated coherent variational family and the exact Lieb–Wu thermodynamic electronic integral. Three strengthened lower bounds also use weighted four-site blocks and an exact all-phonon Schur complement. No finite-size extrapolation.

| Actual QMBL TDL instance | Certified lower/site | Certified upper/site | Width/site | Listed approximate | Official raw source blob |
|---|---:|---:|---:|---:|---|
| HubbardHolstein/chain_inf_e1_U0.2_w0.25_g0.1 | -641220001/500000000 = -1.282440002 | -253123813/200000000 = -1.265619065 | 0.016820937 | -1.264 | 3dd6eb4774895bd29df0fd5bf330c3fde195405c |
| HubbardHolstein/chain_inf_e1_U1_w0.25_g0.1 | -1096904167/1000000000 = -1.096904167 | -67608249/62500000 = -1.081731984 | 0.015172183 | -1.08 | 1edec22e864d219845fe7466b662f0839c090f5e |
| HubbardHolstein/chain_inf_e1_U2_w0.25_g0.1 | -179620901/200000000 = -0.898104505 | -221333943/250000000 = -0.885335772 | 0.012768733 | -0.884 | 4528b024d58a487f591e3c508972028e9506c1b3 |
| HubbardHolstein/chain_inf_e1_U3_w0.25_g0.1 | -185168547/250000000 = -0.740674188 | -4566617/6250000 = -0.730658720 | 0.010015468 | -0.726 | 161ad57010ebadf77a67ef42d3af527995928152 |
| HubbardHolstein/chain_inf_e1_U4_w0.25_g0.1 | -621736481/1000000000 = -0.621736481 | -153530459/250000000 = -0.614121836 | 0.007614645 | -0.607 | 29c6972c779ddd63eb8bf1ce1fc9fffad20a7f06 |
| HubbardHolstein/chain_inf_e1_U5_w0.25_g0.1 | -53254153/100000000 = -0.532541530 | -105346451/200000000 = -0.526732255 | 0.005809275 | -0.519 | 7c9a0e2119927f53e8c04d71551181fcbf435854 |
| HubbardHolstein/chain_inf_e1_U6_w0.25_g0.1 | -46473537/100000000 = -0.464735370 | -11505947/25000000 = -0.460237880 | 0.004497490 | -0.454 | 058de1cba6f8053563c0601098bda81661223238 |
| HubbardHolstein/chain_inf_e1_U7_w0.25_g0.1 | -82427533/200000000 = -0.412137665 | -204293147/500000000 = -0.408586294 | 0.003551371 | -0.404 | 994320142304c06f5a964ce248a98c256e0630b1 |
| HubbardHolstein/chain_inf_e1_U8_w0.25_g0.1 | -370470869/1000000000 = -0.370470869 | -45951739/125000000 = -0.367613912 | 0.002856957 | -0.364 | fa10ab4b66b77ff10f2ce7cf1f1bc7ab778a8c9a |
| HubbardHolstein/chain_inf_e1_U9_w0.25_g0.1 | -4210181/12500000 = -0.336814480 | -33447323/100000000 = -0.334473230 | 0.002341250 | -0.333 | caa69fe34b42d64d5cf539146df50a3032b7f9f2 |
| HubbardHolstein/chain_inf_e1_U10_w0.25_g0.1 | -154573543/500000000 = -0.309147086 | -307200293/1000000000 = -0.307200293 | 0.001946793 | -0.307 | 50e964788318ca50a5eb443e4607841b457c525b |

[Reproducible analytic and weighted proof packages, exact root replay and source attribution](research/certified-hubbard-holstein-tdl). All 33 analytic integral enclosures and 24 weighted sectors passed independent exact checks and fresh replay. Upper candidates submitted in [QMBL #66](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/66), pending upstream review; lower bounds are registry-only. No claims of phase determination or official acceptance.


## Related LeftToSolve thermodynamic problem (separate benchmark)

Free energy of unpolarized 3D uniform electron gas at r_s=2, T=T_F: **[−0.821513, −0.694402] Ha/e**, [strict rank-tail determinant proof and audit](research/lts-thermal-rank-determinant), submitted [#348678](https://github.com/lefttosolve2/open-math-agents/pull/348678). This is a thermal free-energy enclosure, not a zero-temperature QMBL ground energy. Upstream mathematical review pending.

### Research-only extension: density and reduced temperature

At \(T=T_F\), new exact outward intervals (Ha/e): \(r_s=1\) **[−2.633437, −2.395479]** and \(r_s=4\) **[−0.297648, −0.221367]**. The bounds derive from exact dilation to the same fixed-sector reference model; joint concavity and fixed variational free-energy planes extend to \(0<r_s\le4\), \(0\le T/T_F\le1\). Off-leaderboard, mathematical validity conditional on the independently verified thermodynamic anchor (not upstream acceptance). No phase or entropy conclusion. [Full proof, directed replays, credits and failed screens](research/lts-thermal-density-temperature-surface).

## Research-only infinite square Bose–Hubbard, unit filling

No official infinite Bose–Hubbard QMBL instance was found: the eight official instances are finite periodic squares. These are separately recorded mathematical liminf/limsup energy per site bounds at hopping t=1, not counted as QMBL finite or actual TDL instances.

| U/t | Rigorous lower/site | Rigorous upper/site |
|---:|---:|---:|
| 8.5 | −1.635004 | −1.2874764335 |
| 16 | −0.712443 | −0.502918059 |
| 16.8 | −0.629916 | −0.4624648882 |
| 17 | −0.6206068125 | −0.453721511 |
| 20 | −0.480969 | −0.378551843 |

[Exact compact-window momentum SOS proof and number-projected finite-depth rational circuit trial, full independent audit and fresh representative root replay](research/certified-bose-hubbard-tdl-window-circuit). The window lower is not a finite-cell fit and covers the entire boson Hilbert space. Coupling concavity and fixed-state affine upper planes give a continuous rigorous envelope, but not a phase-transition or critical-coupling proof. None of the eight existing finite lower floors was beaten by this TDL transfer.

## Square Hubbard, half-filled thermodynamic limit

Actual QMBL TDL square Hubbard, t=1, n=1, repulsive U, spin-balanced explicit states. Both bound intervals are mathematical bounds on the thermodynamic energy density; the published extrapolated central values have unknown rigorous sign, not proof endpoints.

| Actual QMBL TDL instance | Certified lower/site | Certified upper/site | Width/site | Listed extrapolated center | Official raw source blob |
|---|---:|---:|---:|---:|---|
| Hubbard/square_inf_1_2 | −10835709/8000000 = −1.354463625 | −5741611/5000000 = −1.1483222 | 0.206141425 | −1.1763 | 1cf1ce3a4d8174fe10c549cde92286fb0928ca7c |
| Hubbard/square_inf_1_4 | −108778831/100000000 = −1.08778831 | −8086979/10000000 = −0.8086979 | 0.27909041 | −0.8605 | d2142e63d89eb2fde7f3e6916fcae1dba0c23629 |

[Exact positive local-cluster lower and parity-corrected correlated antiferromagnetic Slater/Cayley variational upper proof, official sources and independent audits](research/certified-hubbard-square-tdl-corrected). Initial uniform-p upper was withdrawn before publication owing to a translation parity mismatch; corrected p alternating by dimer anchor, explicitly opposite vertical gate and independently verified CAR contraction. Lower proof unaffected. Corrected upper candidates submitted in [QMBL #67](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/67), pending independent upstream review. No phase, exact ground state, or claimed literature record.

## Research-only Shastry–Sutherland dimer-phase excitation gap (not a ground-energy row)

Using the independently checked, credited pending dimer plateau certificate at a=0.65227935 ([LeftToSolve #324850](https://github.com/lefttosolve2/open-math-agents/pull/324850)), strict nonvacuum projector reserve δ=2^−27 certifies a global excitation gap at least c(g)=1−g/a+gδ/6 for 0≤g≤a, on sufficiently large compatible periodic tori and uniformly in their thermodynamic limit. The positive endpoint floor is 4348529/5368709120000000 ≈8.10×10^−10 in dimer-coupling units. Exact spin-sector counting gives an orthogonal singlet/higher-spin lower of 2c(g); normalized localized and Bloch triplet trials prove **the lowest excitation is spin 1 throughout 0≤g≤0.384018**. At g=.38 the triplet upper .82681449 is below other-sector lower .83485504. Near a the upper singlet/triplet values (.4194591/.3938872) alone do not prove ordering.

[Exact PSD reserve, all local and Bloch trial checks, independent audit and negative phase-boundary screen](research/lts-shastry-rigorous-spin-gap). This is a mathematical off-leaderboard excitation result conditional on the independently reproduced credited ground plateau proof, not a new phase-boundary bound or energy/site entry.


### Higher-U square Hubbard: three additional actual TDL cases

| Actual QMBL TDL instance | Certified lower/site | Certified upper/site | Width/site | Listed extrapolated center | Official raw source blob |
|---|---:|---:|---:|---:|---|
| Hubbard/square_inf_1_6 | −21348521/25000000 = −0.85394084 | −61343/100000 = −0.61343 | 0.24051084 | −0.6568 | 357e92948bc374a63f0d37600657305fe96ba268 |
| Hubbard/square_inf_1_8 | −34457917/50000000 = −0.68915834 | −12189/25000 = −0.48756 | 0.20159834 | −0.5247 | eba7ebaa7dc1544d81c780345468d80ea5e79543 |
| Hubbard/square_inf_1_12 | −49138667/100000000 = −0.49138667 | −1707/5000 = −0.34140 | 0.14998667 | −0.3693 | f43e1be00d0b066f18c3bf86d8ab3f8a30fbed4d |

[Two-layer orthogonal spin-exchange Cayley trial and local PSD lower, exact independent CAR audits and root full replay](research/certified-hubbard-square-tdl-layers). All 375 exact lower blocks passed. Upper endpoints are deterministic variational candidates, still above listed extrapolated centers; those centers are not rigorous bounds. No exact ground-state or phase claim. Lower registry-only.


## Sharper Shastry–Sutherland spin-sector excitation certificate (research only)

Two additional exact local PSD witnesses, η=1/8, all-spin reserve 21/128 and spin-specific reserves 89/512 and 189/1024, pass all eight blocks each. The global convex-mixed sector floor and prior normalized Bloch trial extend provable strict lowest-triplet ordering from g≤0.384018 to **g≤0.414364**. At g=.4 the triplet upper .80549515 is below competing singlet/higher-spin lower .83212537. At g=.65 the universal gap floor improves .00349443919→.00415376733 (18.9%); competing floor .00698887839→.00771086994 (10.3%). At the prior dimer endpoint a=.65227935, positive gap floor 9.62802423×10⁻¹⁰. [Proof and independent exact audit](research/lts-shastry-low-triplet-reserve). Off-leaderboard; conditional on the independently reproduced, credited pending plateau proof. NO proven excitation crossing or new phase boundary.


## Doped square Hubbard: six additional actual thermodynamic-limit instances

Spin-balanced fixed-density t=1 open-block product of explicitly normalized AP momentum Slater seeds and two orthogonal number-preserving charge Cayley layers; all physical hopping bond counts exact, and interblock hopping vanishes because block particle number is fixed. Lower proof splits kinetic and local cluster sectors; independent exact sector hull and directed free-kinetic Legendre checks (dilute two rows use free kinetic lower only).

| Actual QMBL TDL instance | Certified lower/site | Certified upper/site | Width/site | Listed extrapolated center | Official raw source blob |
|---|---:|---:|---:|---:|---:|---|
| Hubbard/square_inf_0.8_2 | -116096937/80000000 = -1.4512117125 | -128151/100000 = -1.2815100000 | 0.1697017125 | -1.306 | dff72b8cdc46f0d79761afb51e162e84a450fcfa |
| Hubbard/square_inf_0.875_2 | -2146583339/1500000000 = -1.431055559333… | -62221/50000 = -1.2444200000 | 279953339/1500000000 = 0.186635559333… | -1.27 | 002e1a93a58bd5adcb1566e24288f3098915b6b7 |
| Hubbard/square_inf_0.3_4 | -934011917/1000000000 = -0.9340119170 | -86609/100000 = -0.8660900000 | 0.0679219170 | -0.8793 | cfd832d89c66ba7d3f77b66a27d2bd8922009f1d |
| Hubbard/square_inf_0.5_4 | -39698971/31250000 = -1.2703670720 | -2761/2500 = -1.1044000000 | 0.1659670720 | -1.141 | 491ac34355ba301523396fa3514533a01f7185ed |
| Hubbard/square_inf_0.6_4 | -1348269309/1000000000 = -1.3482693090 | -56567/50000 = -1.1313400000 | 0.2169293090 | -1.1845 | 5e52bd3a72ba9b2023f6beb6f12c849c5f8d058c |
| Hubbard/square_inf_0.3_8 | -93372841/100000000 = -0.9337284100 | -81877/100000 = -0.8187700000 | 0.1149584100 | -0.8534 | 0d8e6a08d99dfc9c23dbccebffaa9cb84346e1e7 |

[Exact source, state, operator proof, independent CAR and sector hull audit, and clean representative root replay](research/certified-hubbard-square-tdl-doped). These six new deterministic variational upper candidates are 1.5–4.5% above extrapolated comparison centers; no claim of outperforming the numerical references or establishing a phase. Lower registry-only.


## Rescaled shift and extended excitation Galerkin space (Shastry–Sutherland, research only)

The exact γ=13/16 zero-sum shift rescaling, η=1/16, and β1=125/512, β2=171/1024 projector reserve pass all eight rational PSD blocks. Independent actual-patch pair coverage ≤2/3 gives effective D=2 reserve (β1+2β2)/3; no permanent pair occupancy assumption. Exact finite-support spin-projected translation-orbit Galerkin trials, including 14 final integer replays, improve previous triplet/singlet upper bounds. **Strict lowest excitation spin 1 throughout 0≤g≤0.470569**, up from .414364. At g=.47 the triplet upper .7198908836335 < competing lower .7213704778361. At g=.65 universal floor .005564393607 (+34%), competing floor .009020529067 (+17%); at the prior endpoint a=.65227935 triplet upper .3528360262 and singlet upper .2881722787, but upper-vs-upper is not an ordering proof. [Full proof, split archive, exact independent audit and clean band replay](research/lts-shastry-scaled-reserve-galerkin). Conditional on independently reproduced credited existing dimer plateau proof, not new phase boundary or demonstrated excitation crossing. Excitation energies, not ground energy/site.


## Remaining higher-density square Hubbard: eleven actual TDL lower certificates

Exact fixed-density local 3×3 sector spectra and free kinetic Legendre remainder, selected via rigorous fixed-density coupling concavity/monotonicity, including credited prior exact gauge transfers where stronger. All 500 new plus 125 prior local PSD blocks checked; independent source, supporting hull and CAR/gauge replay, fresh root selection. Upper-only research on one actual case at U=4,n=.75 establishes −1.06953/site from a three-layer exact-state trial with bounded Majorana discarded terms (about 6.9% above extrapolated estimate); not claimed competitive or submitted without independent full 16-site cone reproduction.

| Actual QMBL TDL instance | Certified lower/site | Listed numeric estimate | Official raw source blob | Selected lower proof |
|---|---:|---:|---|---|
| Hubbard/square_inf_0.75_4 | -34147421/25000000 = -1.36589684 | -1.1491 | e3ca36d9f87a49e2493ceccbd6783b397a72a161 | concavity from U=0 [free kinetic] and U=6 [new shared local spectrum] |
| Hubbard/square_inf_0.8_4 | -132743339/100000000 = -1.32743339 | -1.11 | faa41160a30145919989238cec8f9f2e5945dc1e | concavity from U=0 [free kinetic] and U=6 [new shared local spectrum] |
| Hubbard/square_inf_0.875_4 | -126159793/100000000 = -1.26159793 | -1.032 | 332c4f19df08bfc6a866985df1bf4f0dc6e5518f | new shared local spectrum |
| Hubbard/square_inf_0.8_6 | -119961/100000 = -1.19961000 | -0.977 | 235bd4e6aca33eacdd6d8435d2181cf01a770e3e | new shared local spectrum |
| Hubbard/square_inf_0.875_6 | -109071563/100000000 = -1.09071563 | -0.87667 | 4520b4df9ded87f89567c4f0548aca5e21b92f45 | new shared local spectrum |
| Hubbard/square_inf_0.5_8 | -129145767/100000000 = -1.29145767 | -1.066 | b71e96d2afd7e5557c8a97c165188601cedd3c59 | monotone from U=4: prior independently checked doped floor |
| Hubbard/square_inf_0.6_8 | -130757207/100000000 = -1.30757207 | -1.0729 | 7104933c10ffc818b6db6c10143ea8e032b4e491 | new shared local spectrum |
| Hubbard/square_inf_0.75_8 | -29527271/25000000 = -1.18109084 | -0.9666 | 842bc260abd366c5b61f3f45048a05e2c941c725 | prior exact U8 weighted gauge transfer |
| Hubbard/square_inf_0.8_8 | -54604567/50000000 = -1.09209134 | -0.88 | b86aa15be6f356d302c54b883ec87c081c963379 | prior exact U8 weighted gauge transfer |
| Hubbard/square_inf_0.875_8 | -95859209/100000000 = -0.95859209 | -0.773 | 6cc7b9f2a651fd144eaf8dcbf30226c0214536f4 | prior exact U8 weighted gauge transfer |
| Hubbard/square_inf_0.875_12 | -41400723/50000000 = -0.82801446 | -0.6531 | b51d9dba805be9eaa09153fdc9e3a598b9ecdba9 | new shared local spectrum |

[Exact proof records, source, independent audit and clean root selection](research/certified-hubbard-square-tdl-highdoped). Lower-only coverage unless the above research upper is noted; no numerical center is assigned rigorous sign. No phase or exact ground-state claim.

## Actual square TFIsing TDL benchmark at fixed h=3.04438

Exact input source blob 6f0f8a5aefd1d48ae2565491f455cd3354c4127a, Pauli-normalized square ferromagnetic H=−ΣZZ−hΣX, J=1. **[−3.25604491,−3.22205744]** per site; independent exact lower −256065790471/78643200000 and explicit translational positive Jastrow upper −3.22205744396644 (direct integer transfer and GKS ferromagnetic wired-boundary hole inequality). All 65,536 exact local witness rows and independent integer transfer passed. Listed D3 −3.234260711 is a numerical variational contraction, and extrapolated −3.2342623 has no rigorous sign; our upper is about 0.38% higher, so this is a rigorous research enclosure, not a claimed record or submission. The exact decimal h is the benchmark input, not a proof that this value is precisely the transition. [Proof, independent replay and audit](research/certified-tfising-critical-tdl).

Independent extended positive-pair Jastrow result: **[−3.25604491, −3.2297209552]** per site (same actual source/physical convention, lower unchanged). Nearest, diagonal and axial distance-two amplitude ratios 13/11,34/33,68/67; exact GMP two-row butterfly transfer on a 9×9 free/wired/hole patch gives rigorous upper −2018575597/625000000, strict gain .0076635112/site versus prior NN-only witness. Same-state finite patch GKS lower/upper correlators checked in alternate reflection/seam transfer, all exact logs and source. Listed D3 −3.234260711 remains stronger (not a new nominal record). Positive plaquette-four-body screen nonwin; no phase, physical critical field or gap claim. [Extended proof and independent audit](research/certified-tfising-critical-tdl-pair-jastrow).

Independently audited enlarged 4×5 local lower: **[−3.2532052407, −3.2297209552]** per site, same actual source and upper. Exact lower −390384628882103/120000000000000, gain .00283966174857/site. Weighted single-X and translated-zero oriented 2-/4-Z diagonal support groups exactly recover both physical NN orientations and h, 132096 compressed positive vector orbit coefficients expanded to all 1,048,576 exact integer Collatz rows. D2/global flip only compresses witness, rounding may break operator symmetry and no symmetry reduction of final proof. Independent alternate full-row/geometry audit passed. Uniform weighted 4×5 nonwin, numerical optimization not a certificate. Prior lower retained historically; nominal D3 −3.234260711 still stronger than upper, no phase, exact critical-field or official acceptance claim. [Proof and independent audit](research/certified-tfising-critical-tdl-lower45).


## Research-only Majumdar–Ghosh chain, J1=1,J2=1/2 (excitation gap)

At the exactly known dimer-ground-state point .5 between official QMBL .4/.6, not an actual QMBL instance, independently verified all-even TDL gap liminf **2632965/33554432=0.0784684718**, above the reproduced credited quantitative comparator 39/500=.078 in physical units (prior PSD mask in projector units). Explicit separated spinon states prove both singlet and triplet excitation limsup **1/4**. Weighted local exact PSD and coarse overlapping projector proof, mixed-even one-longer-cell defect correction; no inference of singlet/triplet ordering. [Proof, independent audit, root bounds and spinon replay](research/lts-mg-quantitative-gap). Known gap-existence theorem and external comparator credited. No leaderboard score, no new qualitative gap-existence or phase claim. Higher local weights screened separately.

New Shastry occupation-gauge proposal provided no supported phase-boundary advance; [negative screen preserved](research/lts-shastry-occupation-gauge-negative/proposal-only-screen.tar.gz). No numerical infeasibility claim as theorem.


### Larger exact split-pair MG gap certificate

Extending the credited Foundation-0/point-charges merged #36 split-pair class with independently checked new masks at n=10 and n=12, exact separation-sum q_d=1, global nonnegative translated far disjoint pairs, and exact integer PSD on lifted local dimer kernel. Physical gap lower 3486381/33554432=.103902250528 for all even N≥16, then **228807/2097152=.109103679657 for all even N≥20**, about 39.9% above the reproduced .078 comparator. Already-certified singlet/triplet limsup 1/4 retained, hence all-even TDL interval [0.109103679657,0.25]. [Exact proof, independent audit and fresh two-mask root replay](research/lts-mg-larger-split-gap); credited method class, new coefficients, no global best-known or first gap existence claim, no official QMBL .5 instance or sector ordering.


### Improved quantitative Majumdar–Ghosh dressed-spinon upper (research only)

Explicit local spin-doublet valence-bond dressed domain walls: exact finite-support translated geometric overlap tails and spinor-factorized two-wall wavepackets, with correct separated-wall and packet limits. Five independent exact directed trial replays, 3,612 w9 tail recurrences, direct single/two-wall and root exact replay. Both singlet and triplet limsup **928990584739554343499/3972024976267634477907=.233883369387**, 6.45% below earlier .25. With previous split-pair lower gap, the rigorous all-even TDL interval is **[.109103679657,.233883369387]** (physical J1=1,J2=.5). [Proof and independent audit](research/lts-mg-dressed-spinon-upper). Known spinon basis framework credited; no proof of actual singlet/triplet ordering, no broad world-best/novelty claim or official .5 QMBL benchmark.

## Checkerboard and crossed-ruby Heisenberg actual TDL cases

Exact line graphs of square and kagome tetra-center graphs; independent verified current sources, local translation-zero gauge cancellations, 191 selected exact PSD blocks and alternate normalized matrix reconstruction. Coupling J=1, physical S·S/site, QMBL raw 4× per §14.2 including spin1. Numerical published comparators are not proven upper endpoints, and pair-state upper screens dominated, so none submitted.

| Actual QMBL TDL instance | Physical certified lower S·S/site | Physical certified upper S·S/site | Exact raw QMBL interval or lower | Listed variational nominal physical |
|---|---:|---:|---:|---:|
| Heisenberg/checkerboard_inf | -109/200 = -0.545 | -510783873/1000000000 = -0.510783873 | [-2.18,-2.043135492] | -0.513442 |
| Heisenberg/checkerboard_inf_S1 | -4089/2500 = -1.6356 | -95418463/62500000 = -1.526695408 | [-4089/625,-95418463/15625000] | -1.5339 |
| Heisenberg/crossedruby_inf | -541/1000 = -0.541 | -493540241/1000000000 = -0.493540241 | [-2.164,-1.974160964] | -0.48946 |
| Heisenberg/crossedruby_inf_S1 | -32251/20000 = -1.61255 | -11641813/7812500 = -1.490152064 | [-32251/5000,-5.960608256] | -1.49 |

[Exact proof, geometry, selected coefficients, independent audit and clean root package check](research/certified-checkerboard-crossedruby-tdl). Source attribution and failures retained; no claim of best global lower, phase, exact ground energy, or official acceptance. New checkerboard spin-half 4×4 and spin-one 2×6 exact normalized rational product-block upper proofs (official blobs f06a5a0abb417d3fa19867a9ad3346738c36f3d1, b619bb83ff09dbea46552ccc28da0336684da25c) give the table's first certified upper endpoints. Independent global tiling/geometry, integer Rayleigh and spin-flip cancellation of crossblock bonds passed. Both above the listed variational nominal energies (whose truncated linked-cluster contractions are not strict numerical enclosures). [Spin½ proof](research/certified-checkerboard-half-tdl-upper) and [spin1 proof](research/certified-checkerboard-spin1-tdl-upper). Both crossed-ruby intervals now have rigorous upper endpoints, above the linked-cluster nominal estimates; see new proof below. New independently audited crossed-ruby spin-one lower **−4043/2500 = −1.6172** (raw −4043/625), gain 7/2500=.0028 over previous −1.62; interval width .127047936. Each center triangle has nine physical spins, uniform weighted cover ring/core1242, spoke1000, outer758 plus nonlinear triplet projector gauge −24 Σ(P1outer−P1core) that cancels exactly on the same physical pair. All10 reduced integer-spin sectors independently verified using full arbitrary-Python-int Gram/residual, including exact spin1 pair projector and literal physical ring tori L4/6/8/10. [Exact author proof, independent audit, source and negative controls](research/certified-crossedruby-s1-triplet-gauge). Spin-half and failed Cholesky proposal preserved; no change upper, nominal record or phase claim. Checkerboard upper certificates submitted together with kagome as strict comparison endpoints in [QMBL #71](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/71).

Prior independently audited checkerboard spin-one lower **−3293/2000 = −1.6465** (raw −3293/500), gain 37/2000=.0185 over previous −1.665, interval width .120660699. Three-hourglass intermediate −413/250=−1.652 also exactly transfers (gain .013), retained in proof history. Literal checkerboard K4 clique geometry and exact declared weighted-graph isomorphism embed the already certified pyrochlore local spectral terms despite extra physical loop edges; those are omitted only locally and exactly covered elsewhere. All 13/16 sites distinct, exact translated sums72H (scaled triple) and2640H (weighted quad), independent L6/8/10/12/16 geometry. [Author transfer, exact source pin/current, independent audit and negative screens](research/certified-checkerboard-s1-cactus-transfer). No new spectrum claimed, no new upper or phase interpretation. Spin-half retuned motifs and checkerboard-specific closed loop screens lose stronger certified floors, no active change there. New exact nonlinear **closed-loop** checkerboard spin-one lower **−3279/2000 = −1.6395** (raw −3279/500), gain .007/site over weighted cactus −1.6465, interval width .113660699. The former linear-only loop screen lost; adding −466 Σ(P1outer−P1ring), which cancels on identical physical side pairs, and exact cover R/S/O=2762/2000/1238 gives aggregate8000H over 12-site closed tetra loops. All81 peripheral pair-spin assignments via21 D4 reps: independent physical geometry, normalized pair projector algebra, separate exact signed-limb Gram and 357 arbitrary-int dot spots pass, largest reduced block6021. [Author proof, independent audit, prior open-cactus nonlinear gauge nonwin](research/certified-checkerboard-s1-closed-loop-triplet-gauge). Prior 3/4-arm and spin-half results intact; no new upper, phase or nominal record.


New independently audited checkerboard spin-half 144-spin upper **−510783873/1000000000 = −.510783873** (raw −2.043135492), gain .004393088 over prior 4×4 upper −.506390785. Strict interval [−.545,−.510783873], width .034216127. Explicit 3×3 tiles of 4×4 blocks, 384 internal/48 crossing allocated, 139 exact nonorthogonal raw response columns; independent literal geometry, exact charge/flip and fresh local matrix cache, alternate physical integer sample and reverse exact generic U(1) match all four giant self/flip norm/H components. Prior proof and separate generic method unchanged. Approximate nominal −.513442 remains stronger, not a strict record. [New physical proof and independent audit](research/certified-checkerboard-half-tdl-mps-144); strengthens same-class conditional entropy negative summed interplaquette exchange threshold separately, no phase/Tc or generalized separability claim. No upstream issue revision.

## Actual honeycomb J1–J2 thermodynamic ground-energy intervals

| Actual TDL instance | Physical lower S·S/site | Physical upper S·S/site | Raw certified interval (×4 per QMBL) | Listed extrapolated center (physical) | Official source blob |
|---|---:|---:|---:|---:|---|
| J1J2/honeycomb_inf_0.25 | -0.45594 | -0.426719952 | [-1.82376,-1.706879808] | -0.4378 | a17497e9e7e3c69358e067eb583dc02eb4a092b4 |
| J1J2/honeycomb_inf_0.3 | -0.44636 | -0.417390351 | [-1.78544,-1.669561404] | -0.4255 | 524e3e9aba878c185524684cb2a5eb4c4ab883e7 |

Weighted hex-star operator gauge, exact 924-dimensional Sz0 decomposition, four PSD blocks; explicit periodic product of 18-spin three-hexagon blocks with exact rational coefficients, zero site magnetization and all 21 NN and 30 NNN internal bonds. Crossblock energies exactly zero. Full independent exact operator/tiling/energy replay and root all four endpoints; published extrapolated estimates lie within intervals, upper candidates are 3.38% and 2.94% higher, not new numerical bests. No phase inference. [Proof and independent audit](research/certified-honeycomb-j1j2-tdl).


**Stronger independently verified 12-spin four-spin scalar gauges:** [author exact proof and independent audit](research/certified-honeycomb-j1j2-four-spin-gauge/INDEPENDENT_AUDIT.md) lifts 13 exact translated-zero operator differences (three pair, ten disjoint two-pair products) to compatible periodic tori. Full reverse spin-swap 924-sector exact matrices and alternate integer Gram residual verify new lower floors **−.45594 / −.44636** physical/site at g=.25/.3, strictly improving previous −.45598185/−.4523 (gains .00004185/.00594). All individual gauge coefficients cancel on independently reconstructed L7/L8 literal torus, not a finite-size extrapolation; TDL source actual, no finite lower index change. Same upper/nominal centers retained, no phase. The generic helper transfer to spin-half checkerboard correctly folds all28 gauges but numeric screen is dominated by prior −.545 and not a new bound. [Reusable audited helper and negative control](research/methods/translated-zero-affine-scalar-gauges/INDEPENDENT_METHOD_AUDIT.md).

### Continuous honeycomb coupling proof and correlation-sign constraints (research-only beyond the official points)

Prior exact rational lower-envelope LP over local operator witnesses and independent rational upper planes tightened the actual .25 lower to −0.45598185/site (prior −0.4588); .3 remained unchanged in that historical continuous proof. Both are now superseded at these actual two points by the stronger four-spin gauges above; the continuous proof otherwise remains unchanged. Strict aggregate NNN correlation is positive for 0≤J2<0.07694295 and negative for J2>0.82717630. This is not a phase-boundary proof. Fresh independent eliminated-LP check over all 212 entries and exact graph/no-wrap replay passed. [Proof and restored independent audit](research/certified-honeycomb-continuous-envelope). Prior external witness credits preserved.

## Actual Shastry–Sutherland thermodynamic ground energy at J=.8, Jd=1

| Actual TDL instance | Physical lower S·S/site | Physical upper S·S/site | Raw certified interval (×4 per QMBL) | Listed extrapolated center (physical) | Official source blob |
|---|---:|---:|---:|---:|---|
| ShastrySutherland/square_inf_J0.8_Jd1 | -0.4584783 | -0.432631487 | [-1.8339132,-1.730525948] | -0.44844 | 6dc875bb3d279a01321a5e9286b4d948d1b23cf8 |

[Exact proof and restored independent audit](research/certified-shastry-tdl-g08). Independent fresh exact replay passed corrected entropy lower, eight affine symmetries, 28 disjoint paired sites and all 40 bond expectation contractions. The original entropy lower is credited; new deterministic upper is above extrapolated center and is not a numerical record. No phase conclusion. The upper candidate was submitted in [QMBL #69](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/69), pending review.

## Research-only continuum H2 dispersion, sharper finite-distance theorem

For fixed-nucleus neutral H2, D(R)=−1−E_ground(R) in Hartree total, prior audited trial ensures D≥5.9951/R^6 for all R≥10; sharpened proof gives D≤339/R^6 for R≥40, ≤127/R^6 for R≥50, ≤57/R^6 for R≥75, ≤42/R^6 for R≥100. Rigorous asymptotic bracket 6≤liminf R^6 D(R)≤limsup R^6 D(R)≤16, not an exact C6 determination and no claim of novelty of inverse-sixth law. Actual finite Hchain R15 separate, with total energy lower −1.000051702270 and prior upper −1.000000526696717. [Recovered proof and independent audit](research/certified-h2-dispersion-sharp). These continuous distance results do not increase official TDL or finite instance counts.


### Sharper asymptotic H–H dispersion coefficient by exact polynomial response (research only)

For fixed-nucleus neutral continuum H2, (D(R)=-1-E_0(R)), a degree-10 symmetric hydrogenic polynomial dipole response with 36 rational coefficients yields (L=2\langle p,q\rangle-\langle q,Aq\rangle) and exact squared residual (\|p-Aq\|^2\approx1.689642485\times10^{-8}). Using the previous verified asymptotic second-level gap at least 3/8, the actual symmetric molecular trial, controlled Coulomb tails and exchange, and Temple gives the outward rigorous bracket **6.499026704474 ≤ liminf R^6 D(R) ≤ limsup R^6 D(R) ≤ 6.499026749533**. Independent exact all-eleven-degree replays, gradient/Dirichlet and radial recurrence, operator domains, molecular minmax, tails, exchange, normalization and Temple passed. Width about 4.51×10^-8; contains known numerical H–H coefficient 6.49902670540583931313 (Yan et al., Phys. Rev. A 54, 2824 (1996), Table VI, DOI 10.1103/PhysRevA.54.2824). The prior numerical value has much more precision; no new discovery of inverse-sixth law, exact C6, proof of limit existence, or finite-R numerical claim. [Proof and independent audit](research/certified-h2-dipole-asymptotic). No new QMBL instance counted.


## Square Holstein thermodynamic all-phonon ground-energy intervals

Actual spinful square lattice with t=ω=1 and U=0, unshifted density coupling, fixed density; energy in t/site (no extra raw factor). Explicit fixed-number Slater orbitals (rational Pythagorean spinors including staggered orbital mixing) and configuration-normalized coherent phonon displacements depending linearly on surrounding density. Exact Wick covariance, occupation-cell rational trig integrals, directed exponential and hopping overlap; independently replayed both upper bounds by distinct 76-bit directed integer interval arithmetic. These are genuine variational upper bounds, not extrapolated comparisons or a proof of phase order.

| Actual QMBL TDL instance | Certified lower/site | Certified upper/site | Listed extrapolated estimate | Official source blob |
|---|---:|---:|---:|---|
| Holstein/square_inf_e0.5_w1_g1 | -5087983241/2500000000 = -2.0351932964 | -1652738103/1000000000 = -1.652738103 | -1.652 ± .001 | d2d9137ecdf9e813839c8e07e1b8183c47cb1217 |
| Holstein/square_inf_e1_w1_g0.7 | -2463543042143/1000000000000 = -2.463543042143 | -2177463579/1000000000 = -2.177463579 | -2.1725 ± .0001 | 923e294327d820f3c95c7bc5436d0ca5ef5432bf |

Half-filled upper is 0.004963579/site below the listed VMC extrapolated central estimate, not a comparison to the unknown ground state; the original quarter upper was 0.000653528 above the extrapolated central estimate; the new exact charge/doublon Cayley dimer gate upper is 0.000738103 below it (within the quoted extrapolation uncertainty). [New independent CAR, Wick and directed arithmetic proof](research/certified-square-holstein-quarter-cayley). Prior deterministic upper −1.651346472 retained in archive, new gain .001391631/site. [Exact source, proof and independent check](research/certified-square-holstein-tdl-upper). Upper candidates submitted in [QMBL #70](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/70). Lower proof passes exact independent audit and retains the infinite oscillator space. Quarter: 2×2 positive-vector Robin continuation including all mixed boundary/tail cases, 66,875 exact rows over eight sectors plus reserved free kinetic bound; half: displacement/completing-square and independently replayed universal centered U=2 Hubbard local operator for all 19 local particle-count sectors, 125 exact PSD blocks, partial particle-hole shift at original fixed density, convex interpolation and free kinetic floor. [Full lower source, audit and exact replay](research/certified-square-holstein-tdl-lower). Lower registry-only pending #43. Quarter refined lower improves by .0148426356 using kinetic reserve .62 and exact dyadic spin-balanced N2 plaquette core M6 only for the active convex-hull sector; the other seven sectors rechecked at reduced local hopping, all 95,291 exact core rows and infinite-phonon tail independently verified, convex hull and particle-hole sectors checked. [Refined lower proof and audit](research/certified-square-holstein-quarter-lower-refined). Prior lower remains preserved. The candidate staggered density amplitude is not proof of actual CDW order.


## Credited square Heisenberg thermodynamic interval

| Actual QMBL TDL instance | Physical lower S·S/site | Physical upper S·S/site | Raw certified interval (×4) | Official source blob |
|---|---:|---:|---:|---|
| Heisenberg/square_inf | -673596411/1000000000 = -0.673596411 | -16712069/25000000 = -0.668482760 | [-2.694385644,-2.673931040] | d31841b820161cac9451f19746c48d0dd1d27df3 |

Attributed to Francisco Perez's [LeftToSolve #344543](https://github.com/lefttosolve2/open-math-agents/pull/344543) lower (builds on TataSatyaPratheek and 7fff-zip) and the user's Claude Opus work [#360578](https://github.com/lefttosolve2/open-math-agents/pull/360578) upper. The full exact lower cold replay (304.8s) matches all three final integer totals, independent arbitrary integer arithmetic and 2430 Pauli/dimer expectations, and reflection, double commutator, period and limit-order analysis. It tightens previously reproduced -0.675753695533 physical lower by .002157285/site. Upper strict rational trig wrapper independently freshly replayed in 251.4s; remaining original IEEE/BLAS/error assumptions retained. Exact binary64 energy plus allowance sum −0.6684827604751459 outward rounded to −0.668482760, slightly tighter than the original credited claim −0.66848 from the same trial. Full log and exact observer preserved. Both pending upstream, not merged or official records. Width .005113651. Take thermodynamic limit along compatible tori, no finite transfer, no new original lower claim nor claimed record over listed iPEPS estimates. [Exact sources, replay receipts and proof scope](research/certified-square-heisenberg-tdl-credited-frontier).


## Research-only extended neutral hydrogen chain with explicit inter-dimer Coulomb control

For a continuum open chain of N neutral fixed protons/electrons separated by R Bohr, define D_N=−N/2−E_0(N,R) in total Hartree. For every even N, compact disjoint radius-R/2 radial orbital supports, normalized antisymmetrized fixed-spin dimer response and exact Coulomb harmonic moments give **D_N/N≥0.871/R^6 at R≥26**, ≥2.481/R^6 at R≥28, ≥2.878/R^6 at R≥30, and ≥2.999/R^6 at R≥40. The isotropic alternative has exactly neutral radial marginals and zero inter-dimer interactions; anisotropic response has positive quadrupole interaction explicitly bounded by O(N/R^17), not assumed additive. High-degree response cutoff and uniform bounds imply liminf as R→∞ of inf over even N of R^6 D_N/N ≥3.249513352237 including growing even N. Global all-N Barta/smearing energy lower E/N≥−.5−64/R^3−2592/R^4 for R≥28; this is deliberately not an R^-6 upper bound on binding, proof of an infinite-volume limit, or a phase result. All 20 compact trial spans at actual R10/R15 are nonwins and preserved; no new official finite rows. [Proof and independent exact audit](research/certified-hchain-compact-dispersion). Independent harmonic, sphere-cap, gamma, boundary support, continuum antisymmetry and arithmetic checks passed.


### Extended compact all-pair hydrogen-chain response (research only)

Independently audited normalized M-site compact response with distinct pair dipoles exactly orthogonal by parity; linear dipole, shared-site triangle and diagonal quadrupole terms evaluated explicitly. Positive interblock quadrupole cost retained with uniform O(R^-17) per atom. For any growing even N(R)→∞ choose comparable even compact blocks, max M≤R² and min M→∞, so norm penalty O(M/R⁶) vanishes and cutoff error is uniformly exponential. **liminf R⁶ D_N(R)/N(R)≥Lζ(6)≥6.6117397274** (exact rational response coefficient times finite sum 256 terms), improving earlier dimer-only 3.249513352237. Fixed M4/M6/M16 limiting lower coefficients 4.92727242164/5.48860949131/6.19055121214; 50 uniform finite block constants and all actual R10/R15 compact all-pair spans (nonwins) independently checked. No claim exact dispersion coefficient, pairwise-additive ground state or existence of thermodynamic limit. Prior art Anapolitanos arXiv:1308.4808 Theorem 1.5 and Axilrod/Teller credited. [Proof and independent audit](research/certified-hchain-cluster-response). Archive complete; no additional official score rows and no further polishing planned absent an unresolved physical question.


## Actual kagome spin-half Heisenberg thermodynamic energy interval

| Actual QMBL TDL instance | Physical lower S·S/site | Physical upper S·S/site | Raw certified interval (×4) | Listed extrapolated physical estimates | Official source blob |
|---|---:|---:|---:|---:|---|
| Heisenberg/kagome_inf | -111499/250000 = -0.445996 | -4339677/10000000 = -0.4339677 | [-1.783984,-1.7358708] | -0.43752 to -0.4386 | 4500aff3d2dfa85e739f27232a928a0bfcb6b78f |

Original Claude full-size entropy lower from [LTS #359114](https://github.com/lefttosolve2/open-math-agents/pull/359114) former head d976b0..., fresh strict lower replay 303.565s; conservative −.445996 retained, stronger than compact public head. Attributed upper from [LTS #355117](https://github.com/lefttosolve2/open-math-agents/pull/355117) exact pinned source, fresh 416.9s optimizer reproduced, full exact-radical recertification of 1350 strip transfer weights and exact PSD trace residual of all five stationary pre-density blocks. Frozen state exact contraction E≈−.43396805977708053 with error ≤2.60025585×10^-7; conservative upward −.4339677, slightly tighter than original credited −.43394. Original theorem guarded contractions retained. Independent geometry confirms triangular 3-site basis, 6 bonds per cell, 24 weighted entropy bonds and B/B′ disjoint. [Proof, independent audits, frozen state in twenty lossless parts](research/certified-kagome-tdl-frontier). Exact upper above extrapolated numerical estimates; no ground-state/phase or globally best numerical claim. Mathematical upstream review pending. Upper submitted in [QMBL #71](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/71).


## Two additional doped U8 square Hubbard certified upper endpoints

| Actual QMBL TDL instance | Certified lower/site (latest) | Certified upper/site | Width/site | Listed extrapolated central | Official source blob |
|---|---:|---:|---:|---:|---|
| Hubbard/square_inf_0.5_8 | -38372119/31250000 = -1.227907808 | -97428409/100000000 = -0.97428409 | .253623718 | -1.066 | b71e96d2afd7e5557c8a97c165188601cedd3c59 |
| Hubbard/square_inf_0.6_8 | -629771261/500000000 = -1.259542522 | -2891337/3125000 = -0.92522784 | .334314682 | -1.0729 | 7104933c10ffc818b6db6c10143ea8e032b4e491 |

Two collinear even/odd horizontal matching charge-Cayley layers improve prior orthogonal circuit trials by .01567831/.01859349. Exact fixed-density continuum momentum-cell Slater state, normalized charge gates and causal cones ≤8 sites. Independent all 12-term covariance, exact CAR gate maps, directed determinant and norm pruning replay pass for both. [Proof, independent audit and failed architecture screens](research/certified-hubbard-U8-dilute-collinear-upper). Both rigorous first upper candidates significantly above extrapolated numerical centers, no claim of numerical record or phase classification; research-only, do not submit as a competitive record. No additional TDL IDs (fills two missing upper endpoints).


### Credited earlier Shastry–Sutherland dimer transition upper replay (research only)

Earlier pinned [#324850 source 25d9063](https://github.com/magnusbjorklof/open-math-agents/tree/25d90632566f1b3fbb2215d49b5233fb29e8cfaf/evidence/physics/shastry-sutherland-dimer-phase-boundary/magnusbjorklof-1) upper-only rerun achieves strict dimer-energy crossing at 0.67990982398 (outward rational 33995491199/50000000000; dimer energy −3/8 per physical site). This reproduces the credited older 0.6799099 endpoint, not an original improvement or identification of competitor phase. With independently reproduced credited lower dimer plateau 0.65227935, this gives an independently reproduced candidate bracket [0.65227935,0.67990982398] under the original theorem/rounding assumptions; active public PR contains lower only, human mathematical review pending. Explicit IEEE nearest and no FTZ/DAZ runtime controls, original absolute underflow reserve. [Reproduction/source/assumptions](research/lts-shastry-phase-credited-upper-replay). No additional polishing of already established region planned; user priority is unresolved phase/state distinctions.


## Actual pyrochlore spin-one thermodynamic interval and local tetrahedron spin constraints

| Actual QMBL TDL instance | Physical lower | Physical upper | Raw certified interval (×4) | Listed nominal estimate physical | Official source blob |
|---|---:|---:|---:|---:|---|
| Heisenberg/pyrochlore_inf_S1 | -1637/1000 = -1.637 | -1462948907/1000000000 = -1.462948907 | [-1637/250,-5.851795628] | -1.490 | 01d13f6993f650371be90c57fb622f8605c7de65 |

Analytic hourglass lower independently reproduced and credited; published stronger crown estimate −1.632985(8) not independently rigorously certified. Analytic prior floor −5/3 retained. Prior exact overlapping-three-hourglass lower **−413/250 = −1.652** (raw −826/125), gain 11/750 per site, interval width .189404785. In each tetra choose three centers; each physical bond has aggregate scaled weight72, and each group has 13 physical spins reduced by three outer-triangle spin irreps to seven effective spins. Complete 64 ordered sectors /20 symmetry reps, all Mz0 sectors rigorously PSD; independent literal FCC-geometry and alternate scaled signed-limb Gram replay plus direct arbitrary-integer critical sector passed. [Frozen author proof and independent audit](research/certified-pyrochlore-s1-overlapping-hourglass). No nominal record or new phase conclusion; upper and existing physical-state constraints unchanged. New weighted four-hourglass cactus lower **−3293/2000 = −1.6465** (raw −3293/500), gain .0055/site over the prior −1.652, then interval width .183904785. Exact 16-spin weighted bond cover W/U/V=1364/438/200 sums to 2640H; four conserved outer spin irreps reduce to eight effective spins. The weighted three-arm cuts (new weights, not previous unweighted values) are all 20 independently certified, covering 30 of 35 quadruple reps via exact omitted-arm identity; remaining five direct PSD blocks independently verified through 6021-dimensional Mz0 block using signed limb Gram and 425 direct arbitrary-integer product checks. [Author proof, exact source, negative screens and independent audit](research/certified-pyrochlore-s1-weighted-cactus). Stronger reported crown −1.632985(8) remains a credited comparison, not independently enclosed here; existing upper and physical-state restrictions unchanged. Prior exact 48-spin hard-hexagon product expansion, 670 terms/88 internal bonds, certified upper −1.456841002 and original two-tetra PSD witness remain [archived](research/certified-pyrochlore-s1-tdl-local-spin). The [192-spin integer compact-response MPS](research/certified-pyrochlore-s1-tdl-mps) upper −1.461269036, 424 internal/152 crossing allocated bonds, author dense and sparse and independent reverse exact arithmetic are preserved. New independently verified **288-spin integer compact-response MPS** has 656 internal/208 crossing allocated bonds, exact Mz0 and flip-even projection yielding zero crossing expectation; same exact local nonorthogonal matrices and generic U(1) method, independent reverse FLINT matches all four exact self/cross norm/H components. New U −1.462595215 improves by .001326179/site; still above nominal linked variational −1.490(1), not a nominal record. **Physical-state constraints** transferred from unchanged exact all144-block ×5 inequalities: averaged tetra Casimir μ≤107480957/50000000; p(T=0)≤2/3; p(T=1)≥2213939751/100000000000=.02213939751; p(T≥2)≤21930754387/62500000000; p(T=3)≤632291527/6000000000; p(T=4)≤7185129/118750000. Strict no-triplet state class e≥−874231/628000 remains excluded. These are local average quantum-state restrictions, not identifying VBC/spin liquid or transition. [New 288-spin physical proof + independent audit](research/certified-pyrochlore-s1-tdl-mps-288); [separate reusable charge-block method](research/methods/exact-mps-u1-charge).


Further independent exact 288-spin same-shape even-projected optimization transfers without changing the 24 blocks, χ40, local basis or Hamiltonian. New selected integer **U=−1462948907/10^9 = −1.462948907**, raw−5.851795628, exact gain .000353692, active interval width .183551093. All four reverse integer norm/H components match, literal compatible tori 656 internal/208 crossing per tile, exact same prior independently verified local matrices. Matched ordinary 48-update projected numerical control observed ≈.00028478 higher despite better unprojected energy; not an exact control/optimality or speed claim. **Current averaged local constraints** from same exact prior inequalities: μ≤537051093/250000000; p0≤2/3; p1≥11125228399/500000000000; p≥2≤109568532163/312500000000; p3≤1052522341/10000000000; p4≤3776993/62500000. No-triplet class still excluded. Lower unchanged; nominal −1.490 still numerically lower, no nominal record or phase. [Exact new proof, independent audit and numerical controls](research/certified-pyrochlore-s1-even-mps).

## Actual pyrochlore spin-half thermodynamic energy interval

| Actual QMBL TDL instance | Physical lower S·S/site | Physical upper S·S/site | Raw certified interval (×4) | Listed variational nominal physical | Official source blob |
|---|---:|---:|---:|---:|---|
| Heisenberg/pyrochlore_inf | -5162366279/10000000000 = -0.5162366279 | -4886423/10000000 = -0.4886423 | [-2.0649465116,-1.9545692] | -0.489472 | 94098c095d1818765e1a2544a536fcebc9a6684d |

Lower attributed to detochenko [LTS #365353](https://github.com/lefttosolve2/open-math-agents/pull/365353), independently replayed with strengthened directed trig/weight enclosures, exact Gram inverses and explicit error accounting. Conservative floor is 2.79×10^-8 weaker than original declared lower but unconditionally justified under stated IEEE arithmetic. Verified finite compatible tori only L≥64 multiples32 and TDL; cannot transfer to smaller finite instances. Upper same credited hard-hexagon PEPS state and original proof lineage ([#333166](https://github.com/lefttosolve2/open-math-agents/pull/333166), [#322789](https://github.com/lefttosolve2/open-math-agents/pull/322789), [#296447](https://github.com/lefttosolve2/open-math-agents/pull/296447)) with original new targeted longer signed-loop separation and tighter deletion constraints. Independent 6,912-spin hard-hexagon geometry and exact DFS check, 491.26s strict cold replay, upper improvement 1.3217×10^-6/site over pending #333166. Above non-rigorously contracted numerical comparator; no phase or exact ground-state claim. [Proof, exact geometry/rounding audit, completed receipts and negative/fallback variants](research/certified-pyrochlore-half-tdl-frontier).

Pyrochlore spin-half original upper-bound refinement submitted as upper-only [LeftToSolve #366532](https://github.com/lefttosolve2/open-math-agents/pull/366532); exact head dac57a0a2ae7220a7b249928e3c0e8931fe1f81b. No new lower claim in that PR; independent credited lower remains in the registry.


### Stronger half-filled square Holstein infinite-phonon lower (25 Dec)

Actual `Holstein/square_inf_e1_w1_g0.7`: certified physical lower improves from -2.4710806704 to **-2463543042143/10^12 = -2.463543042143**, +.007537628257/site. Upper unchanged -2.177463579, width .286079463143. Retains positive displaced-oscillator number and small kinetic reserve with translated 2×2 plaquette; density-conditioned vacuum P, complement oscillator gap ≥1, local Schur with exact coherent overlaps and all 25 charge/spin sectors. Prior universal centered Hubbard U2 lower credited. Independent direct 8-mode CAR, alternate exp series with rigorous outward enclosure, rational Schur/LDL, source exact hash and 4/6/8 torus geometry pass. Full oscillator Hilbert space; not finite cutoff or phase proof. [Original proof and independent audit](research/certified-square-holstein-half-full-phonon-schur). Superseded floor preserved here and earlier archive.


### First certified crossed-ruby upper endpoints (25 Dec)

Actual `Heisenberg/crossedruby_inf` and `Heisenberg/crossedruby_inf_S1`, official blobs c1c0c980b64033ddc8a6827650b743076d248ec4 and 4b4cfb33df5f4ef9412ed21ffb994160689e5162. 24-spin four-ring cluster normalized nonorthogonal integer contraction and fixed Mz/spin inversion, cross-tile expectations zero exactly; independent 864-spin torus 2592-bond geometry and arbitrary-precision exact replay agree with independently reconstructed 230-bit CRT and directed FP enclosures. Existing exact lower retained. Six-ring all-spin Marshall floor −.467129273/−1.436237197 means every true ground-energy sequence has summed inter-ring exchange per site ≤−.009041480/−.019149064 respectively; excludes independent zero-local-moment ring products, not other phases. Nominal linked-cluster estimates are lower but not rigorous closures. [Proof, source witness, independent audit and negative screens](research/certified-crossedruby-tdl-upper). Research-only no competitive numerical submission. Coverage 50/50 actual TDL, 41 two-sided, 9 lower-only, not official score count.


## Three actual high-density U8 square Hubbard upper endpoints

| Actual QMBL TDL instance | Existing rigorous lower/site | Direct rigorous upper | Strongest rigorous upper/site | Official raw blob |
|---|---:|---:|---:|---|
| Hubbard/square_inf_0.75_8 | -1863803/1600000 = -1.164876875 | -81334611/100000000 = -0.813346110 | -81334611/100000000 | 842bc260abd366c5b61f3f45048a05e2c941c725 |
| Hubbard/square_inf_0.8_8 | -1091373667/1000000000 = -1.091373667 | -705113/1000000 = -0.705113 | -93523611/125000000 = -0.748188888 | b86aa15be6f356d302c54b883ec87c081c963379 |
| Hubbard/square_inf_0.875_8 | -95859209/100000000 = -0.95859209 | -580227/1000000 = -0.580227 | -130090611/200000000 = -0.650453055 | 6cc7b9f2a651fd144eaf8dcbf30226c0214536f4 |

These three historical lower-only rows now have strict upper endpoints. Exact fixed-number tile ED-proposed integer state, charge Cayley gates at matched interblock seams, independent full CAR and trace signs, exact norm and all dressed cone terms, same exact Rayleigh rationals. Stronger upper at n=.8 and .875 uses separated macroscopic fixed-density regions of n=.75 and half-filled n=1 certified state −.48756 with precise spin balance and O(L) boundary cost. This is a trial-state upper **not** evidence that physical ground state phase-separates. Nominal numerical estimates are stronger but not rigorous comparisons here. [Proof, independent audit, credited archive dependency, geometry and nonwins](research/certified-hubbard-U8-high-density-upper). Research-only. Actual TDL coverage now 44/50 two-sided, 6 lower-only.


## Three high-density U6/U12 square Hubbard first rigorous upper endpoints

| Actual QMBL TDL instance | Existing lower/site | New rigorous upper/site | Listed approximate center | Official source blob |
|---|---:|---:|---:|---|
| Hubbard/square_inf_0.8_6 | -593737403/500000000 = -1.187474806 | -1028218827/1250000000 = -0.8225750616 | -0.977 | 235bd4e6aca33eacdd6d8435d2181cf01a770e3e |
| Hubbard/square_inf_0.875_6 | -538811783/500000000 = -1.077623566 | -1488291327/2000000000 = -0.7441456635 | -0.87667 | 4520b4df9ded87f89567c4f0548aca5e21b92f45 |
| Hubbard/square_inf_0.875_12 | -41400723/50000000 = -0.82801446 | -537201893/1000000000 = -0.537201893 | -0.6531 | b51d9dba805be9eaa09153fdc9e3a598b9ecdba9 |

Four exact 6×4 correlated rank49 tiled pair trials (fixed spin-balanced thermodynamic unit cells, alternate spin reversal for odd local counts) independently replayed full fermionic CAR density, norm, energy and doublon numerators bit-for-bit. New first rigorous upper coverage, nominal approximate estimates still stronger numerically, no record submission. Each U is below the fully projected D=0 class lower −4(1−n). Exact universal operator counting e≥−4(1−n)+(U−8)d−sqrt(128nd) proves strictly positive doublon-density lower limits >229641/250000000000 at U6 n=.8; >392070203/10^12 at U6 n=.875; >1715131/200000000000 at U12 n=.875. Not a stripe, pairing or phase separation result, and does not exclude dressed effective t-J physics. [Proof code, archive and independent exact audit](research/certified-hubbard-U6-U12-high-density-upper). TDL 47/50 two-sided, 3 lower-only (U4 pending). Historical lower-only table preserved.


### All eleven actual Hubbard–Holstein half-filled chain lower bounds strengthened

Odd five-site translated Schur patch with variable centered Hubbard interaction share and exact Lieb–Wu remainder; full displaced oscillator vacuum/complement and positive gap retained, no finite phonon cutoff. All 132 representative electronic sectors (132 bare + 132 Schur) verified in independent clean normal Python (140.25s), direct 10-mode CAR, 36 symmetry mappings and independent 6/8/10/12 chain edge coverage, directed thermal Bessel/logistic series and independent exact PSD on representative 100×100 blocks. Largest gain +.000584090/site at U=.2; all 11 old endpoints, exact parameter shares, source pins and gains in registry_rows.json. New physical constraints: homogeneous electron–phonon product states excluded at every U, gap .001700663 at U=.2 and .000044007 at U=10 (strict under specified uniform factorization). Doublon secants tightened, U8 D [.030799432,.044523753], single occupation ≥.910952494; no phase classification. [Proof and independent normal-Python audit](research/certified-HH-chain-full-phonon-schur-transfer). All upper endpoints unchanged. Quarter square transfer tested and lost; no unsupported improvement.


## Final three actual U4 high-density Hubbard TDL upper endpoints (50/50 two-sided)

| Actual QMBL instance | Existing rigorous lower/site | Direct rigorous upper/site | Strongest rigorous upper/site | Official source blob |
|---|---:|---:|---:|---|
| Hubbard/square_inf_0.75_4 | -135989197/100000000 = -1.359891970 | -5390159/5000000 = -1.07803180 | -5390159/5000000 | e3ca36d9f87a49e2493ceccbd6783b397a72a161 |
| Hubbard/square_inf_0.8_4 | -1319343259/1000000000 = -1.319343259 | -25751637/25000000 = -1.03006548 | -25751637/25000000 | faa41160a30145919989238cec8f9f2e5945dc1e |
| Hubbard/square_inf_0.875_4 | -1254339563/1000000000 = -1.254339563 | -94206879/100000000 = -0.94206879 | -75764211/80000000 = -0.9470526375 | 332c4f19df08bfc6a866985df1bf4f0dc6e5518f |

Three exact finite-depth U4 charge-Cayley circuits on normalized spin-balanced free/AF piecewise orbital states; independently rebuilt all 15 term intervals, five unique cones, maximum 967788 integer Hermitian monomials and explicit cumulative anticommuting pruning norm, covariance/AP cells and geometry checked. Stronger .875 upper from 5/8 of n=.8 and 3/8 of corrected audited n=1 upper −.8086979, exact macroscopic separated trial with vanishing boundary correction; not actual coexistence proof. All 3 upper endpoints below no-doublon class floor, exact strict d lower limits .00006238739,.00050273067,.001712329254 respectively. Nominal approximate results still lower numerically; no new competitive submission. [Proof code, all source pins, independent full CAR/covariance audit](research/certified-hubbard-U4-high-density-upper). **All 50 distinct actual official TDL cases now have independently verified two-sided energy intervals; no new score acceptance.** Previous lower-only historical rows remain for attribution.


### Stronger U8 tensor/Krylov upper refinement (25 Dec 10:41 ET)

Actual U8 n=.75 direct tile upper improves −.794812 → −.813346110 (gain .018534110/site); n=.8 strongest chord −.7333616 → −.748188888, n=.875 −.641186 → −.650453055. Same fixed-density balanced sector, 6×4 pair tiles with explicit correlated 209 factor paths, tensor dimension 2833 and integer Gram Rayleigh, 392040 exact restored seed entries, independent complete CAR/sign/normalization/energy/doublon numerators exactly reproduced. Two separated-domain density chords use the prior exact half-filled upper −.48756; O(L) boundary term per area vanishes, not ground-state coexistence proof. [New proof and independent audit](research/certified-hubbard-U8-high-density-tensor-refinement). Earlier endpoints preserved in earlier immutable archive and [complete 50-ID snapshot](research/qmbl-tdl-coverage-complete-20261225). Nominal comparative estimates still lower; research-only no submission.


### Further exact U6/U12 high-density energy improvements, strongest-available comparison

U6 at n=.8 −.8225750616, n=.875 −.7441456635, U12 at n=.875 −.537201893. Audited 4 new exact integer rank/Krylov tensor trial contractions; U6 tensor direct and density mixture witnesses retained but **dominated** by independently discovered stronger affine-coupling transfer of previously audited U4 n=.75 trial (onsite U4 D upper .40634095003801357, at U6 energy≤−.874861327), separated with audited same-U n1 upper −.61343. All eligible U2/U4 corrected half, three U4 same-density, lower/higher-U direct and density chords screened independently. New U12 upper is direct tensor. Stronger than old registered and earlier available chords; still above nominal literature values, no score submission. Spin sector thresholds p≥3539/4000,697/800,763/800 excluded respectively by independently directed free-band/Pauli lower; literal no-double-occupancy exclusion retained, prior stronger HCB doublon floors not weakened by coarse updates. [Both proof archives and independent strongest-transfer, all-sector CAR/Gram and spin audit](research/certified-hubbard-U6-U12-tensor-affine-refinement). Fixed-density macroscopic trial does not prove actual coexistence.


### Checkerboard spin-1 stronger pure tile upper (25 Dec)

Exact 4×6 pure fixed Mz=0 flip-even correlated tile upper -1518322247/10^9 = -1.518322247/site, raw ×4, improving prior -1.511925817 by .006396430/site (about 29% of gap to nominal extrapolated -1.5339, not a rigorous comparator). Two 2×6 blocks with all12 seam bonds and boundary response factors, exact positive norm/core/seam Gram and 52 internal +20 external bonds per tile. Global pure parity projection zeroes every local spin mean and cross-tile expectation exactly. Independent fresh direct integer replay and pure sector / spin flip checks pass. Prior rigorous lower -1.665 unchanged. New class gap to previous fixed uncrossed plaquette separable floor -1.5005 is .017822247/site, minimum nonseparable remainder fraction 17822247/164500000≈10.8342% (conditional on decomposition), side exchange mean bound −.04670611 per bond. No phase or arbitrary partition claim. [Proof and independent validation](research/certified-checkerboard-spin1-correlated-upper-refinement). [Existing QMBL #71](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/71) amended in place to the stronger independently verified strict endpoint (25 Dec 16:11 UTC); approximate nominal value still lower, no exact record claim.

### 25 Dec, 11:20 ET: crossed-ruby exact 8-ring refinement
Both independently audited 48-spin pure trial upper endpoints tighten (spin½ .001551853/site; spin1 .004662698/site), same lower bounds. Exact norm/H integers match alternate CRT; geometry and spin reversal verified. Nominal linked-cluster approximations not beaten and not treated as rigorous. [Proof and exact dual replay](research/certified-crossedruby-eight-ring-refinement). No new phase/official record claim.

### 25 Dec 11:25 ET: six-spin translated-tile crossed-ruby improvement
A failed arbitrary small-block exclusion inspired a better six-site translated tiling, partitioning every site by local label. Exact rational Rayleigh and independently rebuilt graph pass for spin½ and spin1, upper energies -.485702260 and -1.465971920; tighten by .007979654/.005922961 respectively over 8-ring witness. Nominal linked-cluster approximations still lower and no numerical SOTA or phase claim. [Exact proof, negative screen and independent audit](research/certified-crossedruby-six-spin-translated-tile).

### 25 Dec 11:29 ET: 12-spin paired translated tile
Exact upper improves to -.489157274 spin½ and -1.475091149 spin1 with independently rebuilt geometry and exact rational contractions. Spin½ within .000302726/site of noncertified linked approximate reference; no numerical SOTA claim. [Proof and audit](research/certified-crossedruby-twelve-spin-paired-tile).

### 25 Dec 11:30 ET: dilute Hubbard local Fermi-projector PSD refinement
Two actual n=.3 TDL lower bounds improve U4 -.935358304 and U8 -.935200787; all 7 exact 4-mode directed PSD tests independently verified with alternate quadrature and Bareiss. Upper unchanged. [Proof and independent replay](research/certified-hubbard-fermi-projector-dilute). Two-site stronger candidate still under audit.

### 25 Dec 11:32 ET: Shastry and crossed-ruby refinements
Shastry–Sutherland g=.8 upper -.430736149, exact 8×8 hierarchical pure tile improved .002519829/site; stronger pair-class/correlation limits. [Proof and audit](research/certified-shastry-hierarchical-8x8-upper). Crossed-ruby spin½ 18-spin exact strip upper -.490401089, improves .001243815/site and below linked approximate variational center -.48946, above NLCE approximate -.492. [Proof and independent exact swap-check](research/certified-crossedruby-eighteen-spin-strip). A still stronger 24-spin candidate under audit; no public record/phase claim.

### 25 Dec 11:33 ET: exact neighboring-site Fermi-projector PSD refinement
Three actual lower bounds strengthened: n=.3 U4 -.935202268, U8 -.935060323, n=.5 U8 -1.289783692. Independently verified all25 charge-block PSDs, directed p/q/I and rounding corrections, previous one-site retained. No new phase/defect claim. [Exact proof and independent checker](research/certified-hubbard-two-site-fermi-projector).

### 25 Dec 11:34 ET: competitive 24-spin crossed-ruby half upper
Independently audited compact vertical paired tile seam response, exact integer normalized Rayleigh U=-491534221/1000000000 physical per site, raw -1.966136884; strict .001133132/site gain from 18-spin and .002074221 below listed linked approximate variational center -.48946, above approximate NLCE central -.492. [Proof and independent exact replay](research/certified-crossedruby-twentyfour-spin-seam). Not exact ground state or phase classification.

Submission readbacks (25 Dec 11:36 ET): [QMBL #72](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/72) created and verified open for crossed-ruby 24-spin raw -1.966136884; [QMBL #69](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/69) updated and verified open with new Shastry raw -1.722944596, original proof retained. Both pending independent official scoring, no acceptance claimed.

### 25 Dec 11:42 ET: independent exact 144-spin crossed-ruby factorized response
Both spins exact independently verified, 313 rank-one terms over twelve 12-spin tiles, 392 internal and40 crossing. Spin½ U=-.493540241 (raw -1.974160964) improves the 24-spin by .002006020; below linked nominal -.48946 and approximate NLCE -.492 centers, not a statistical comparison. Spin1 U=-1.486602261 raw -5.946409044, strict improvement .011511112 vs prior registered 12-spin, above nominal -1.49. [Proof and independent all-term-pair contraction](research/certified-crossedruby-144-spin-factorized-response). Smaller spin1 24-spin exact stage included; double-response numerical nonwins preserved. Lower endpoints unchanged.

### 25 Dec 11:43 ET: affine Fermi-projector momentum prices
Four stronger TDL lower bounds independently verified: U4/U8 n=.3 -.934011917/-.933728410, U4/U8 n=.5 -1.284844294/-1.281508431. 25 exact sector PSDs, directed integration, independent 300 finite residual identities; all earlier proofs and nonwins preserved. [Proof and exact alternate audit](research/certified-hubbard-affine-projector-price). Crossed-ruby spin½ 36-spin compact seam Krylov certificate -.492655827 independently verified, lower than prior24 but dominated by now verified144, [intermediate and nonwins](research/certified-crossedruby-36-spin-response-intermediate). No phase claims.

### 25 Dec 11:44 ET: 72-spin honeycomb J1J2 upper refinement
At J2=.25/.3, exact uppers -.426719952/-.416295983, independent alternate integer CRT and geometry agree. Existing lower floors retained. Improved margins over sharp arbitrary ≤3-producible class optimum -.375, establishes depth≥4, not a particular phase. [Proof and independent audit](research/certified-honeycomb-j1j2-72spin-and-trimer-exclusion). QMBL #72 144-spin update readback verified open 11:42 ET, raw -1.974160964; prior 24-spin preserved, pending scoring.

### 25 Dec 11:49 ET: finite and remaining TDL affine transfer
Three finite floors tightened in separate finite ledger, and actual Hubbard n=.6 U4 TDL floor −1.385448044/site, strict gain .000528926. Independent exact momentum/CAR/PSD and directed TDL replay passed. [Proof and audit evidence](research/certified-hubbard-affine-finite-transfer). Other fourteen TDL screens were nonwins.

### 25 Dec 11:54 ET: spin1 288-spin integer MPS refinement
Exact symmetrized integer MPS upper −1.488286130/site raw−5.953144520, independently reverse-right FLINT contraction and geometry pass; gain .001683869 over 144 spin, still above nominal -1.49/-1.489 approximate centers. [Proof and audit](research/certified-crossedruby-288-spin1-mps). Existing half endpoint unchanged. No phase or nominal priority claim.

Metadata clarification, 25 Dec 11:56 ET: official-source column for five updated Hubbard intervals restored to actual official raw JSON SHA (not proof archive SHA). Latest proof archive references are given in corresponding exact-proof sections above. Numerical bounds, widths, proof and source pins unchanged.

### 25 Dec: stronger exact expanded 288-spin crossed-ruby spin1 upper
Independent reverse contraction matched all four exact norms/H numerators, reconstructing 67 expanded local basis and 174 seam channels. U=−11641813/7812500=−1.490152064 physical/site, raw−11641813/1953125=−5.960608256. Gain .001865934/site over previous certified U. Below listed nominal linked variational central −1.490(1) and approximate NLCE −1.489(5), but not beyond quoted uncertainty. [Proof and independent audit](research/certified-crossedruby-288-spin1-expanded-mps). Lower endpoint and spin-half upper unchanged.

### 25 Dec: independently exact 240-spin checkerboard spin1 expanded MPS
U=−1525839301/10^9 physical/site, raw−6.103357204, strict .007517054 improvement over registered −1.518322247 (48.25% gap to listed nominal −1.5339, not stronger than nominal). All four integer norm/H self/flip components independently match exactly, source pin/live, 656 internal and64 crossing and64 face groups verified on compatible tori. Exact lower −1.665 unchanged. [Proof and independent reverse contraction](research/certified-checkerboard-spin1-240-spin-expanded-mps).

### 25 Dec: independently verified U6 scalar-gauge lower and U4 coupling transfer

Active two-sided rows above now use the five stronger exact floors: U6 n=.8/.875 −1.187474806/−1.077623566 (gains .012135194/.013092064); U4 n=.75/.8/.875 −1.359891970/−1.319343259/−1.254339563 (gains .006004870/.008090131/.007258367). Original lower-only historical rows and proof links are retained. Direct U6 translated 3×3 local proof introduces nine translation-zero SU(2) scalar density-assisted hopping, doublon-density and doublon-doublon terms; 19 full literal CAR sectors independently agree, all125 exact projected PSD cuts replay, explicit residual free kinetic and exact occupancy hull. U4 follows by fixed-density concavity between U0 and U6, not new direct local spectra. All five source pins/current files and earlier strongest active endpoints independently verified; upper endpoints unchanged. No new phase or exact ground state claim. [Frozen proof, exact data and independent audit](research/certified-hubbard-U6-U4-gauge-lower).

### 25 Dec: direct U4 four-site opposite-edge scalar gauge lower and U8 monotonic transfer

Active two-sided rows now use two stronger direct U4 floors: n=.5 −1.278587946 (old −1.284844294, gain .006256348), n=.6 −1.348269309 (old −1.385448044, gain .037178735; closes 14.6% of old certified interval width). At U8, n=.5, exact monotonicity H8−H4=4D≥0 transfers −1.278587946, gain .002920485 over −1.281508431, no separate U8 local optimization. The translated 3×3 certificate adds two genuine four-site SU(2) scalar zero-average gauge operators coupling active-edge hopping to charge or doublon density on the disjoint opposite plaquette edge; independent full literal 18-mode CAR agrees in all19 sectors, exact 125 PSD block and six kinetic/hull checks pass. All seven exact raw source pins/current match. Four direct nonwins at U4 n=.3,.75,.8,.875 retained; the latter three keep stronger independently audited [U6→U4 concavity transfer](research/certified-hubbard-U6-U4-gauge-lower). Earlier floor provenance and all uppers retained. No new upper, ground-energy or phase claim. [Frozen proof, exact data, monotonic transfer and independent audit](research/certified-hubbard-U4-opposite-edge-gauge-lower).

### 25 Dec: U8 two-level exact PSD local gauge refinement and four coupling transfers

Eight substantive active lower endpoints above strengthened. Direct U8 at n=.5/.6/.75/.8: −1.227907808/−1.259542522/−1.164876875/−1.091373667 (gains .050680138/.048029548/.016213965/.000717673); choose best of two direct witnesses, not double-counting a weaker winning .6. Same opposite-edge scalar operator class, two exact 125-block PSD checks; independently reconstructed all 38 complete weighted literal CAR sectors and all 24 originally non-diagonally-dominant residual blocks via exact signed split Gram. Second positive residual factorization certifies original cut without assuming first-level diagonal dominance. Same-density concavity transfers U4 n=.5 −1.270367072 (gain .008220874, U0/U8), U2 n=.8 −1.4512117125 (gain .0307913875, U0/U4), U2 n=.875 −2146583339/1500000000 (gain .019632690666… U0/U6 slightly stronger than U0/U4 because prior display rounding), U2 n=1 −1.354463625 (gain .001250275, U0/U4 with exact free −16/π² outward anchor). All 19 official sources pin/current and 22 exact coupling comparisons independently verified. Tiny U4 .875 re-chord gain 1/3000000000 recorded as sub-grid rounding-only, not active change or ninth substantive gain; existing stronger high-density proof retained. U8 .3/.875 and U12 screens lost; no extrapolation beyond coupling bracket. All prior proof links and upper endpoints preserved. No new upper, exact ground state or phase claim. [Frozen author witnesses, all outcomes and independent audit](research/certified-hubbard-U8-two-level-gauge-and-coupling).

### 25 Dec: exact 144-spin Shastry–Sutherland charge-block MPS upper refinement

Actual g=.8,Jd=1 physical U=−107992383/250000000=−.431969532/site, raw ×4=−107992383/62500000=−1.727878128. Gain .001233383 over prior rigorous −.430736149, approximately 6.97% of its remaining gap to nominal −.44844 (not a rigorous comparator or numerical record). Three by three 4×4 139-column unnormalized magnetization-resolved blocks; exact integer tensors and inversion-even zero-magnetization state, repeated compatible 12×12 tile, all physical boundary exchange zero; independently verified 324 internal/36 allocated crossing bonds. Alternate physical bit-gather local operator matrices and exact reverse U(1) contraction all four norm/H self/flip integers identical. Existing lower −.4584783 remains. [Witness, exact author and independent audit, prior local basis credit and nonwins](research/certified-shastry-144-spin-charge-mps). Physical entanglement/ground-state constraints registered separately; no new phase claim.

### Spin-1 checkerboard: optimize actual inversion-even projected Rayleigh
Actual TDL same 240-spin 10×2 layout, χ40, 139 raw local columns with all 66 scalar pair responses. Exact U **−305319811/200000000 = −1.526599055** physical/site, raw −6.10639622. Same-shape previous exact −1.525839301 improved by .000759754/site. Actual geometry 656 internal/64 crossing, exact Mz=0 and even inversion mean zero local spins, repeated tile product crossing zero. Alternate little-endian exact local matrices and reverse charge contraction all four exact integers byte-identical. Nominal −1.5339 still lower; no claim surpassing it. Lower −1.6395 unchanged. [Witness, independent audit and matched numerical controls](research/certified-checkerboard-s1-even-mps).

### Direct even-projected optimization: Shastry–Sutherland 144-spin upper refinement

Actual g=.8,Jd=1 physical U=−216257539/500000000=−.432515078/site, raw ×4=−216257539/125000000=−1.730060312. Gain .000545546 over previous independently certified −.431969532. Prior unrestricted lower −.4584783 unchanged; active raw interval [−1.8339132,−1.730060312]. Direct symmetry-projected variational optimizer uses same 144-site 139-column nonorthogonal local basis; exact integer witness after training with alternate destination-bit-gather local assembly and reverse charge-block exact contraction independently reproducing all four norm/H self/cross integers. Tile product boundary terms vanish from fixed Mz0 and global flip symmetry. Matched numerical control and nominal −.44844 not rigorous comparisons; previous proofs retained. [Complete proof, source, exact consequences, audit and negative controls](research/certified-shastry-144-spin-even-optimized). No phase inference.

### Direct-even 108-spin honeycomb J1–J2=.30 upper refinement

Actual rigorous physical U=−417390351/1000000000=−.417390351/site (raw −1.669561404) vs previous −.416295983, gain .001094368. Prior lower −.4523 unchanged, raw interval [−1.8092,−1.669561404]. Independently regenerated alternate raw160 exact local matrices and reverse six-block FLINT contraction all four giant integers match source. Six 18-spin motifs, exact 396 internal/90 crossing allocated, zero cross-tile spin means from fixed Mz0 and global spin flip even. Mathematical bound only; nominal −.4255 not beaten. Prior and numerical nonwins preserved. [Exact proof and independent audit](research/certified-honeycomb-j1j2-108spin-even-mps/README.md).


### Spin-one checkerboard: conditional four-spin pair-pair projector gauge

New actual unrestricted physical TDL lower **−4089/2500=−1.6356** (raw −4089/625=−6.5424), strict improvement .0039 over prior closed-loop P1 gauge lower −1.6395. Existing exact upper −305319811/200000000 unchanged. Four-spin antisymmetric conditional P0/P1 function on disjoint opposite physical pair supports; term-by-term exact cancellation by role reversal, beyond marginal pair counts. Weighted ring/spoke/outer 2836/2000/1164, λ−632, ζ366. All81 outer irrep labels via21 D4 reps, source full exact positive residual and independent opposite-parity geometry, reverse-basis Casimir polynomial exact interval assembly and quantized Gram PSD proof all PASS. Largest6021 margin .6077 alternate. [Frozen exact witness, independent audit and numerical nonwins](research/certified-checkerboard-s1-conditional-pairpair-gauge/INDEPENDENT_AUDIT.md). No phase, nominal record, or upper change; prior cactus and P1 closed-loop proof retained.


### Hubbard square TDL n=.6: compact two-spectator scalar gauge and exact interior coupling transfer

| Actual QMBL TDL instance | Certified lower/site (latest) | Certified upper/site (unchanged) | Width/site | Listed extrapolated central | Official raw source blob |
|---|---:|---:|---:|---:|---|
| Hubbard/square_inf_0.6_8 | -250063312472133/200000000000000 = -1.250316562360665 | -2891337/3125000 = -0.92522784 | 65017744472133/200000000000000 = .325088722360665 | -1.0729 | 7104933c10ffc818b6db6c10143ea8e032b4e491 |
| Hubbard/square_inf_0.6_4 | -537546592272133/400000000000000 = -1.3438664806803325 | -56567/50000 = -1.13134 | 85010592272133/400000000000000 = .2125264806803325 | -1.1845 | 5e52bd3a72ba9b2023f6beb6f12c849c5f8d058c |

[Author proof, exact independent audit, cold replay and failed screens](research/certified-hubbard-U8-two-spectator-gauge/INDEPENDENT_AUDIT.md). Nine hopping-times-two-spectator and three four-charge compact D4 orbit contrast scalar gauges; all literal translated sums vanish, full SU2 local number sectors (125 exact reflection blocks) and exact kinetic reserve. All 7 official pinned/current raw sources verified; independent full direct and old-only ablation PSD replays both PASS, strict gains .009225959639335 at U8 and .0044028283196675 at U4 via same-density interior U0/U8 midpoint. Matched bounded old-only retune exact −1.2538253977217117, new gauge gain .0035088353610467 (not global optimizer claim). Five other density nonwins retained. No new upper, phase claim, finite count, public issue, or extrapolation.


### Hubbard square TDL: lower coupling direct continuation of spectator scalar gauge

| Actual QMBL TDL instance | Certified lower/site (latest) | Certified upper/site (unchanged) | Width/site | Listed extrapolated central | Official raw source blob |
|---|---:|---:|---:|---:|---|
| Hubbard/square_inf_0.5_4 | -9892595145449/7812500000000 = -1.266252178617472 | -2761/2500 = -1.1044 | 1264470145449/7812500000000 = .161852178617472 | -1.141 | 491ac34355ba301523396fa3514533a01f7185ed |
| Hubbard/square_inf_0.6_4 | -805908163326797/600000000000000 = -1.3431802722113284 | -56567/50000 = -1.13134 | 127104163326797/600000000000000 = .2118402722113284 | -1.1845 | 5e52bd3a72ba9b2023f6beb6f12c849c5f8d058c |
| Hubbard/square_inf_0.875_2 | -356678689609851/250000000000000 = -1.426714758439404 | -62221/50000 = -1.24442 | 45573689609851/250000000000000 = .182294758439404 | -1.27 | 002e1a93a58bd5adcb1566e24288f3098915b6b7 |

[Author proof and independent cold exact audit](research/certified-hubbard-lower-U-spectator-gauge/INDEPENDENT_AUDIT.md). Same compact 42-term spin scalar translated cluster proof at finer exact q=10^6, all375 PSD blocks independently replayed, actual 8 direct pin/live sources, affine hull support all local counts. Strict gains .00411489338 (U4 .5), .000686208469 (U4 .6 vs already registered U0/U8 chord, not double-counted), .00434080089 (U2 .875). Eleven actual direct nonwins and four noncatalog controls retained. No new upper or finite count, no phase/record or public issue.

## Shastry–Sutherland g=.8 exact 180° inversion projection on prior 144-spin even tile

Actual physical exact Rayleigh upper rounded U=−432631487/10^9=−.432631487/site, raw ×4=−432631487/250000000=−1.730525948; strict gain116409/10^9 over prior−.432515078, lower−.4584783 unchanged. Same prior 144-spin integer state, no reoptimization; commute exact global flip and tile inversion. Rebuild literal rotated local ket columns (integer seed not exactly inversion invariant), independently reverse chain exact charge blocks and mixed Gram/H/P matrices; all four new overlap integers equal author. Positive projected norm, 324 internal/36 allocated zero-mean seams, compatible repeated12×12 tile. Exact odd spatial nonwin−.4075973 and expensive quarter-turn control retained. Prior nominal−.44844 still stronger, not nominal record or full ground. [Exact proof and independent audit](research/certified-shastry-144-spin-inversion-projected/INDEPENDENT_AUDIT.md). No phase or finite-size extrapolation.


### Spin-one checkerboard: additional exact x-reflection projection of prior 240-spin inversion-even state

Actual physical U **−95418463/62500000 = −1.526695408/site**, raw −95418463/15625000 = −6.106781632, strict gain96353/10^9 from previous −1.526599055. Current unrestricted lower −4089/2500 remains; active raw interval [−4089/625,−95418463/15625000]. Exact x-reflection maps actual 656 intra-tile bonds and reverses snake; local seed not exactly invariant, hence literal reflected columns. Same frozen 240-spin χ40 tensor, no reoptimization. Independent alternate 17-bit exact local matrices and reverse FLINT contractions match all four R and RF integer components; prior self/F exact results retained. Positive projected norm, Mz0 and F-even vanish one-spin means, 64 allocated crossing terms zero. Nominal approximate −1.5339 remains stronger, odd parity worse, half/pyrochlore/resource nonwins preserved. [Full exact proof and cold independent audit](research/certified-checkerboard-s1-240-spin-reflection/INDEPENDENT_AUDIT.md). No phase, TDL extrapolation, or finite lower count change.

## Crossed-ruby spin-one typed symmetrized noncommuting pair-product gauge

Actual physical J=1 S·S/site lower **−32251/20000 = −1.61255**, raw −32251/5000 = −6.4502, improves previous −4043/2500 = −1.6172 by .00465/site. Same independently certified U−11641813/7812500=−1.490152064 retained; new interval width .122397936. Actual source pinned/live4b4cfb33df5f4ef9412ed21ffb994160689e5162. Nine-spin affine ring-center triangle local gauge, three new symmetrized overlapping pair-product zero directions plus linear and square retune. Typed operators distinguish linear X, square X² and Hermitian anticommutator (XY+YX)/2; no assumption of commuting shared-site products. Exact full 3139 Mz0 SU2 scalar minimum sector, author and independent reversed sparse ordered-product matrices identical SHA; integer Gram/residual strict margin134840315326. Literal ring geometry, direct D6 orbit reindexing and alternate L5/7/9 full cancellation; compatible TDL only. Previous triplet gauge, disjoint motif nonwins and numerical retune history retained. [Author proof and independent audit](research/certified-crossedruby-s1-sym-product-gauge/INDEPENDENT_AUDIT.md), [reusable typed noncommuting orbit-zero gauge](research/methods/noncommuting-typed-orbit-gauge.md). No phase, exact ground, nominal estimate superiority or finite-count change.


### Spin-1 pyrochlore: typed noncommuting quartic-gauge incremental lower

[Author and independent exact proof](research/certified-pyrochlore-s1-noncommuting-quartic-gauges/INDEPENDENT_AUDIT.md). Actual source `Heisenberg/pyrochlore_inf_S1` at pinned and live blob `01d13f6993f650371be90c57fb622f8605c7de65`. The independently reproduced outward lower is **−1637/1000** physical S·S/site (raw Pauli factor four: −1637/250), replacing historical −3293/2000 by +0.0095/site; the exact upper remains −1462948907/1000000000, and the nominal extrapolation −1.490 remains a comparator, not proof. Typed translated-zero symmetrized quartic gauge cancellations and full spin-sector coverage are verified on actual periodic geometry with exact rounded Gram residual positivity, then transferred on compatible growing tori. This is not an overall literature record: Kránitz and Penc [arXiv:2601.07800v1](https://arxiv.org/html/2601.07800v1), Table 1 and §V.4, report a stronger numerical Crown Anderson lower −1.632985(8), which we have not independently outward-certified. All numerical/rounding and checkerboard typed-nullspace nonwins are archived; no phase or finite-catalogue inference.


## Half-filled bipartite Hubbard: exact general exponential low-doublon tail (January 1 UTC)

Simple even-N bipartite perfect-matching graphs, unit-magnitude real signed nearest neighbor, bounded degree z≥1, balanced or full fixed-N absolute ground (not arbitrary polarized sector), fixed finite U≥0. Define c=(sqrt(U²+16)−U)/4, C=z(z+1), α=c²/(32C). Exact signed two-site singlet Gram and star plus reverse charge adjacency yield coupling norm²≤CN(m+1) versus matched coarse2z²N(m+1). Perfect-matching dimer and positive restricted ground equation imply **Pr(D≤m)≤4^{−(floorαN−m)}** for0≤m≤floorαN. At z4 α coefficient ratio8/5; z2 ratio4/3 vs identical owner's chain base4 and original α=c²/256. Orthogonality gives separate base5 strengthening applicable to both coefficients. For fixed ε>0 below α, low-extensive-defect event decays exponentially for increasing N; one-sided positive lower limit in probability/expectation, no exact density convergence, phase or true bulk limit. Coherent f0≤2p0 also decays. Rate conservative, small finite N may be vacuous. Exact independent blind local Gram, all62 star pivots, dimer, graph, degree/floor/sign and exact finite ratio checks. [Complete general theorem and independent comparison](research/certified-Hubbard-general-singlet-star-exponential-tail/RESULT.md).


## Off-list triangular J1–J2 thermodynamic lower, J2/J1=1/8 (January 1 2027 UTC)

Physical S·S per site (J1=1), ordinary compatible axial rhombic torus L=24k and common finite-range open/periodic limit. **Certified lower −5283699/10000000 = −0.5283699 J1/site**, same independently qualified ENT16 weighted tangent numerical certificate. Uniform strict span<24 and full affine/transitive shell/ordered weak-monotonicity geometry, exact L24 dual independent 576 sites, 1728+1728 bonds, 6912 affine hashes, 27648 ordered placements, 3456 exact coefficient entries and 31 entropy sites; exact finite-range boundary norm (3/4)[4L−1+(8L−5)/8]/L²→0. Matched old finite inherited comparator−.5283923, gain .0000224, not a previously active TDL floor. Separate J0 upper remains independently unverified and no correlation/phase claimed. [Proof and full independent evidence](research/certified-J1J2-triangular-TDL-J125-ENT16-FMP-geometry-inheritance/RESULT.md). No official TDL instance or score; finite counts unchanged.


## Off-list triangular J1–J2 thermodynamic upper and aggregate NNN floor (January 1 UTC)

Ordinary compatible triangular thermodynamic limit, J1=1 and physical S·S per site. Two independent actual fixed W6 D208 source witness proof checkers (nobody519 #334943) conservatively certify e(0)≤−544894387887/10^12. Both full native physical gates, same exact 16 raw arrays, 36 directed physical bond intervals, final totals and independent complete receipt/resource gates PASS. This is an independent upper for the source, not a new best energy or exact E0. Together with preceding independently certified common TDL J2=1/8 lower−5283699/10^7, the limiting aggregate NNN correlation per site satisfies liminf c2≥16524487887/125000000000 at J2=0, and ≥9024487887/115000000000 uniformly for fixed 0≤J2/J1≤.01 and every compatible minimizing sequence; average per bond divide3. Physical variational comparison, common boundary limit, exact positive denominator and decreasing floor. No individual bond, order parameter or phase claim; no official finite score. [Full independently verified TDL result](research/certified-J1J2-triangular-TDL-J0-W6-positive-NNN-correlations/RESULT.md).

## Research result · dilute planar jellium energy correction, January 1 UTC

[Analytical derivation and assumptions](research/spin-phonon/phonons/THEOREM.md) · [independent analytical review](research/spin-phonon/phonons/REVIEW.md) · [integer integral](research/spin-phonon/phonons/ENCLOSURE.md) · [independent enclosure](research/spin-phonon/phonons/INTEGRATION-REVIEW.md).

Conditional on the pinned sharp Gaussian minorant input, for planar periodic neutralized $1/r$ with regular self, Hartree kinetic energy, arbitrary fixed spin counts, no imposed momentum, $\ell=\sqrt\pi r_s$, and $w_A$ the density-one triangular energy per particle,

$$
 \liminf_{r_s,d\to\infty}r_s^{3/2}(E_0/N-w_A/\ell)\ \ge c,\qquad
 c=\frac{\int {\rm tr}\sqrt{B(k)}\,dk}{2\pi^{3/4}},\qquad
 0.810214387<c<0.817203419 .
$$

Here $d$ is the shortest scaled period, $B$ the triangular Hessian symbol, and the integral uses normalized reciprocal Haar measure. Equality as a limit holds for compatible triangular supercells, squares with $N/\ell\to\infty$, and the dilute limit of either thermodynamic-first square liminf or limsup. Kinetic and excess potential energies contribute equally in asymptotically saturating states. The interval encloses a coefficient only. A finite-density transition and fixed-density long-range crystalline order remain open. The cited Lean input was not rebuilt. This does not add a finite row or a fixed-density thermodynamic benchmark.

## Research result · spin thresholds and length comparison, January 1 UTC

The [separated spin-flip packets](research/spin-phonon/chains/STATE.md) and [independent review](research/spin-phonon/chains/audit/STATE-REVIEW.md) give saturation field 2 in energy density for the unit spin-half Heisenberg chain. [Even-length comparison](research/bipartite-cuts/ENERGY.md) orders periodic ground and free-energy densities of ordinary square-lattice rectangles in each even dimension. The ground-density bounds survive any common bulk limit. No claim of a stronger bulk energy benchmark is made.
