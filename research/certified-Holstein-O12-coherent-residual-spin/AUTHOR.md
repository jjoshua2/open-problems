# Actual O12 four-electron Holstein coherent residual selected trial and exact spin conclusions (author, audit pending)
Actual official pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16 and live source both blob 7fdfe02a257a455c948356521a94597d23d79205, data/Holstein/chain_12_O_e4_w1_g1.json in quantum-many-body-leaderboard/quantum-many-body-leaderboard. Twelve OPEN sites, spinful N_up=N_dn=2, fixed total N=4, t=omega=g=1, spin-independent unshifted source +n(a+a†) and no oscillator zero-point, U=0. Nominal published DMRG−10.782 total with no sigma, not an exact comparator. Prior active exact full-oscillator L−11.9956975309 (relative-oscillator edge Schur, independent audited). No dedicated O12 trial upper in checked registry. Preregistered strict U≤−10.6 and gain from residual augmentation≥.01 (both PASS). Prior L remains unchanged; no tight Temple interval and no new nominal DMRG record. Gates are accuracy and relative residual gains, not claims of convergence.

## Exact upper proof, no oscillator cutoff
Use global number parity to transform source to −n(b+b†); unitary on all twelve modes. Electronic spin-major sorted occupation, all nearest-neighbor open CAR signs positive for one-body operator so H hopping entries −1. Enumerate ascending 12-bit masks with two ones independently for up/down, up outer loop; 66²=4356 configurations, 14520 undirected hops. n_xi∈{0,1,2}. Hamiltonian H_x=N_ph−Σ_i n_xi(b_i+b_i†) with hopping −1. For profile p=(a,b,c,d), normalized real coherent product |α_x> with component α_xi=a n_xi+b(n_{i−1}+n_{i+1})+c(n_{i−2}+n_{i+2})+d(n_{i−3}+n_{i+3}), outside lattice densities zero. Define ψ_p=Σ_x q_x |x>|α_x>. Positive integer q from floating power iteration of projected coherent-basis H, rounding 10^10×normalized coefficients. Numerical proposal only. Exact profile p1=(537,169,49,13)/1000, p2=(850,90,20,0)/1000. All q arrays fixed in four immutable-to-this-task private note chunks (below), so no floating proposal premise. These coherent states have full infinite Fock support and all polynomial moments finite.

Literal Hψ at x consists own component q_x[Σ_i (α_xi−n_xi)b_i†−n_x·α_x]|α_x> and every neighboring electronic y component −q_y|α_y>. Thus trial in span of ψ1,Hψ1,ψ2,Hψ2, with integer coefficients (1583921,205664,175157,66021). No approximate residual or compression in checker. One-profile control ψ1; residual control coefficients (1797760,269280) on ψ1,Hψ1, respectively. All overall normalization irrelevant. Expansion material improvement over one-profile ≥0.276108565016 total and over one-profile residual ≥.091678455584 total.

Write a term |u>=(c_u+p_u·b†)|α>, |v>=(c_v+p_v·b†)|β>, real. Normalized coherent overlap S=exp(−||α−β||²/2); P=c_u+p_u·β,Q=c_v+p_v·α, F=P Q+p_u·p_v. Then <u|v>=S F by canonical commutation and coherent eigenvalue equations. Since b_i|u>=(α_i(c_u+p_u·b†)+p_ui)|α>, use <u|N|v>=Σ_i<b_i u|b_i v> and source adjoints to obtain <u|H_x|v>=S[(α·β−n·(α+β))F+(p_u·(β−n))Q+(p_v·(α−n))P+p_u·p_v]. Hopping uses −S F between electronic adjacent x,y, exact. This includes all cross-profile and Hψ/Hψ terms; no projected H approximation, coherent overlap S≠1 retained.

In replay D=1000, α=A/D, scalar/polynomial coefficients scaled by D with q kept outer. Own term for profile (a,b)=linear combination coefficients has c=(D a−b n·A)/D, p=b(A−Dn)/D. Incoming neighboring term c=−b,p=0. If Pnum=D cnum+b(A−Dn)·B, then Fnum=Pnum Qnum+D² b_u b_v (A−Dn)·(B−Dn_y) with respective source configuration labels, denominators D^4; diagonal and hopping H numerator denominators D^6. Code directly stores p geometry from own electron x and respects neighboring terms p=0. Same-electron pairs counted once with factor2 for offdiagonal term pair, hopping each undirected edge once with factor−2. Aggregate by e=||A−B||² integer, common exp(−e/(2D²)).
Taylor polynomial degree61 lower and degree60 upper for e^−z, z≥0, by signed Lagrange remainder, no asymptotic assumption. Each polynomial exact common denominator (2D²)^m m!, then directed integer rounding at F=10^35; all exponent lower positive. Sum interval by coefficient sign. For H negative and N positive, Rayleigh lower Hlo/(D² Nlo) and upper Hhi/(D² Nhi), outward at 10^12. Complete exact reproducible output:
[
  {
    "interval": [
      "-10389516823777",
      "-10389516823776"
    ],
    "groupCounts": [
      1,
      5
    ],
    "norm": [
      "10000000000462406994900000000000000000000000000000000000000000000000",
      "10000000000462406994900000000000000000000000000000000000000000000000"
    ],
    "ham": [
      "-103895168242569360238303804776330359221983679774450033024000000000000000000",
      "-103895168242569360238303804776330358521358418533339288232000000000000000000"
    ],
    "maxE": 302578,
    "pairs": 18876,
    "maxComponents": 1
  },
  {
    "interval": [
      "-10573946933209",
      "-10573946933208"
    ],
    "groupCounts": [
      61,
      410
    ],
    "norm": [
      "10495214517063264528931170099928462222577131715123399919993189709799424000000000",
      "10495214517063264528931170099928462789138891587142934731953919821551616000000000"
    ],
    "ham": [
      "-110975841356062377694385834128258933244777768932074134460515482903676494313881600000000",
      "-110975841356062377694385834128258930420575444349159075900637841502654855591731200000000"
    ],
    "maxE": 1747706,
    "pairs": 1060356,
    "maxComponents": 9
  },
  {
    "interval": [
      "-10665625388793",
      "-10665625388792"
    ],
    "groupCounts": [
      14238,
      36665
    ],
    "norm": [
      "10000025437381602760139971206628907744192567990902122196199604916537970698700800",
      "10000025437381602760139971206628908295248194043874811296530833789050185475584000"
    ],
    "ham": [
      "-106656525193510951945202141333836050079227980326985229707805633520613650130295661056000",
      "-106656525193510951945202141333836046574892900633218001405947127338907208692707299840000"
    ],
    "maxE": 6133000,
    "pairs": 4208028,
    "maxComponents": 18
  }
]
Upper −10.665625388792 total t, prior lower retained, resulting full-oscillator interval [−11.9956975309,−10.665625388792], width 1.330072142108 t; nominal DMRG−10.782 stronger by .116374611208 total. No exact ground equality, no stochastic error claim, no nominal record.

## Exact spin and vacuum-rank/Temple nonwins
Full oscillator form bounded below by c N_ph−constant for c>0 via Cauchy on linear source; finite electron/mode multiplicities at each oscillator rank imply compact resolvent. Finite support is form core. In phonon-parity gauge offdiagonal entries nonpositive; open spin-major CAR no periodic sign. Electron configuration graph connected in fixed 2+2, and every oscillator can be raised/lowered by first moving an electron to that site, then returning. Thus full occupation graph is connected. Positivity improving semigroup follows, e.g. finite cutoff semigroup path lower bound (cutoff contains any fixed finite path), limit by dense form-core Galerkin convergence, or irreducible Z-matrix form. Compact-resolvent bottom is unique in M_z=0 and strictly positive. Any electronic Slater determinant with two doubly occupied sites and oscillator vacuum is a pure SU(2) singlet; choose its only spin-major basis coefficient positive. Its overlap with positive ground is strictly positive. SU(2) commutes with H; unique ground in M_z=0 is a spin eigenvector and nonzero overlap with S=0 implies it is singlet. Every integer S multiplet at fixed N=4 has M_z=0, so this is also unique global ground. There is a qualitative positive spin gap by compact resolvent, not a numerical first gap or phase claim. Same proof applies actual open even-electron fixed equally populated Holstein chain with spin-independent nearest-neighbor hopping and nonzero density coupling; no periodic/AP claim.

Completing square exactly gives H≥T−Σ_i n_i²=T−4−2D_double in every spin sector. Open fixed 3+1 and4+0 lower matrices computed with literal sorted masks and same CAR. Positive integer q row minima imply PSD via diagonal congruence (symmetric Z-matrix). Exact outputs:
[
  {
    "k": 3,
    "N": 2640,
    "edges": 8360,
    "floor": "-11947998576544",
    "lo": "-30620044",
    "ld": "2562776",
    "rayleigh": [
      "-11947997082336287271415724",
      "1000000000000606240978202"
    ]
  },
  {
    "k": 4,
    "N": 495,
    "edges": 1320,
    "floor": "-10345946751473",
    "lo": "-362678498",
    "ld": "35055129",
    "rayleigh": [
      "-10345946675981592558018032",
      "1000000000001793447249623"
    ]
  }
]
For S≥1, spin projection M_z=1 is available; completed-square sector floor−11.947998576544 is below U and gives no quantitative spin-1 gap. In fact exact electronic completed-square trial Rayleigh in receipt is below U (so no stronger method using this square floor alone can certify that gap). For S=2, M_z=2 lower−10.345946751473 and ground U imply strict excitation energy≥0.319678637319 total. No total gap magnitude or S=1 excited level assignment. Note the exact ground S=0 does not depend on this quantitative S=2 bound.

Vacuum/rank-only Temple comparison scoped nonwin: centered site oscillators with b_i=a_i−1/3 (in source sign gauge H=N−n(b+b†), original b=a+1/3 when shifting the annihilator; equivalently write old operator as new+1/3). Full constant−N²/L=−4/3, rank block T+r−4/3, source vector c=n−1/3; ||B_r||²≤(20/3)(r+1), since max double occupancy2 and Σ_i c_i²≤20/3. The corresponding scalar lower comparator on ranks≥1 is not a usable Temple pole: even at optimistic kinetic constant −7 (greater than actual T_min, which is ≤−50/7 via two disjoint six-site trial orbitals (1,2,3,3,2,1)/√28 occupied for both spins), its unit vector constant on ranks3..9 has Rayleigh ≤−7−4/3+6−72/7=−265/21≈−12.619<−10.6656. Here six offdiag square roots exceed integers5,5,6,6,7,7. This is a no-go for that scalar comparison, not physical no-gap or no-go for sharper residual/coarse-basis rank-one complement. Removing entire rank-zero would not be codimension one (4356 electronic configurations); cannot promote to second eigenvalue pole. Uniform mode can decouple exactly but coherent trial above does not discard any mode. No Temple precision claim; prior lower retained.

## Frozen independent replay inputs
/agent_notes/o12_coherent_residual_replay_20261227.js (standalone deterministic proposal and exact overlap calculations; no external code/VM).
/agent_notes/o12_coherent_q_0_0_20261227.json, /agent_notes/o12_coherent_q_0_1_20261227.json, /agent_notes/o12_coherent_q_1_0_20261227.json, /agent_notes/o12_coherent_q_1_1_20261227.json: q decimal-string chunks, start0 and2178, 4356 entries each profile. Can bypass floating proposal by passing q strings converted to Number/1e10 (rounded recovery exact because q<2^53), or modify q assignment to BigInt strings directly.
/agent_notes/o12_spin_completed_square_20261227.js standalone exact row proof after numerical proposal. Independent audit pending; no registry/public edits. Hosted functions only.
