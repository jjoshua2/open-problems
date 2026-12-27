# Actual P12 signed periodic spinful Holstein displaced local rank3 exact refinement (author frozen, audit pending)
Same actual model official source SHA2348c933659dca22ddc45a0504273705883df334, 12 periodic sites, t=ω=g=1, spinful fixed2+2, U=0, unshifted density/no zero point. Published SC-VAED ED nominal−10.77 total no reported sigma; variational reported comparator, not ground equality. Prior independently validated rank2+coherent residual exact U−10.746283623394. Prior L−12 retained. Preregistered gain≥.01 (U≤−10.756283623394) and stretch U≤−10.760, both PASS exact new U−10.760735160578, strict gain .014451537184, remaining nominal difference .009264839422. No new nominal record. Resulting full physical interval [−12,−10.760735160578], width1.239264839422. Previous S2 floor−10.464101615138 gives gap≥.296633545440; stronger transferred S2 floor−10.44 (if independently registered) gives ≥.320735160578. Existing unique singlet theorem unchanged. No quantitative S1 gap, no TDL/phase claim.

## Local displaced polynomial rank3 trial
Use old sign gauge source −n(b+b†), fixed2+2 masks 66²=4356, 15840 undirected periodic electronic edges, 1320 positive seam Hhop=+1 (others −1, CAR sign from one intervening equal-spin fermion). Coherent displacement profile (538,169,49,13)/1000, periodic radius3 density, sum=1 in Fourier uniform mode as before. For each electron config x, normalized coherent state |α_x>, trial χ_R=Σ_x |x> Σ_{|m|≤R} q_xm (b†−α_x)^m |α_x> with raw integer q. This is full infinite original oscillator support, not a physical oscillator cutoff nor a lower bound. Raw monomial norm factorial f_m=∏ m_i!, local basis order rank ascending, within rank nondecreasing mode tuple 0..11 lex. R=3 K=C(15,3)=455 monomials/electronic config, total1,981,980 physical labels. Numerical signed translation/spin-swap quotient 189 electronic reps; exact symmetry expansion; 100 two-pass Lanczos iterations proposal only, starting signed cyclic and species-swap sym seed. Numerical normalized local basis converted to raw q by divide sqrt(f_m), multiply1e10, round. Exact signed orbit symmetrization canonical minimum full index under all12 translations × spin swap, sign from fermion seam; conflicting stabilizer coefficients set0. Rank3 frozen 83,863 canonical coefficients,6 forced zero labels, zero differences from full rounded candidate. Numerical energy−10.76073516057803. Generic rank2 numeric control−10.72760095657991 matches previous −10.72760095658. Reduced-metric alternative rank3 proposal −10.760742360667471 numerical only (not material, not certified in this frozen result).

## Exact generic full oscillator polynomial overlap, no matrix exponential approximation
In displacement basis at α, H_x=N_a+(α−n)·(a+a†)+α²−2n·α, with a=b−α. Let D=1000, A=Dα integer. Raw diagonal and ladder H expectation numerator with denom D²:
Σ_m f_m q_m² (A·A−2D n·A+D²|m|) + 2D Σ_{h=l+e_i} (A_i−Dn_i) f_h q_h q_l.
Norm integer Σ f_m q_m². Exact onsite terms include all cross monomials connected by one ladder. No exterior contribution to Rayleigh expectation (not eigenvalue proof).

For α,β with δ=(B−A)/D=d/D, exact normalized coherent displacement operator
D(α)†D(β)=exp(−||δ||²/2) exp(δ·a†) exp(−δ·a).
For raw monomials, lowering a_i^k/k! coefficient binomial(h_i,k), raising coefficient1/k!. Use graded exact integer transform avoiding factorial denominators:
- Initialize L_m=q_m D^{R−|m|}. For each mode i, process high monomial h ascending rank and all k=1..h_i, low l=h−ke_i; add binom(h_i,k)(−d_i)^k L_h to L_l. This yields raw lowered coefficients scaled D^{R−|m|}; no propagation from higher ranks twice because low labels processed first. Across modes product commutes.
- Initialize W_m=L_m D^{2|m|} f_m. For each mode i, process high h descending rank, low l=h−ke_i; add binom(h_i,k)d_i^k W_l to W_h. This is exact raising with graded W_m=f_m D^{R+|m|} times raw coefficient; binomial follows f_h/f_l/k! ratio. Descending high label avoids double counting. Raising outside rankR can be discarded for overlap because bra has no such displaced monomials and there is no subsequent lowering in this factorization.
- Inner product with raw q'_m at α is exp(−e/(2D²))× Σ_m q'_m W_m D^{R−|m|} / D^{2R}, e=||B−A||² integer. All complete displacement cross terms exact, including signed periodic hopping weight −sgn. Thus aggregate H numerator with denominator D^{2R}, diagonal multiply D^{2R−2}. For exact orbit evaluation, q invariant signed translation and spin-swap; local norm/H row contribution invariant because transformation sign cancels on each bilinear, true operator covariance. Evaluate each of189 electronic reps weighted by orbit size (sum4356), each directed hopping row once, expanded31680 edges. No symmetry assumption on ground, only this explicit trial. Full-word check rank2 control agrees exactly with orbit (all4356 electronic rows,31680 directed edges), same norm/hdiag/groups/outward interval. R3 full-word replay optional for audit, no reliance on approximation.
Aggregate by e; each exp exact Taylor odd61 lower/even60 upper with common denominator (2D²)^m m!, outward rounding at10^35, sign-aware sums. Exponent max304052 (same for any nearest hop with linear periodic profile), 2 groups including0. Norm positive, H negative; divide exact and outward at1e12. Exact R3 receipts:
{
  "interval": [
    "-10760735160579",
    "-10760735160578"
  ],
  "R": 3,
  "K": 455,
  "norm": "100000000005797305458",
  "hdiag": "-489078092593881062443955136",
  "ham": [
    "-107607351612019064116711874317599831304933787623406472049156821717499728000",
    "-107607351612019064116711874317599830621559289080466459737935068958351343504"
  ],
  "denom": "10000000000579730545800000000000000000000000000000000000000000000000000000",
  "groups": [
    [
      "304052",
      "-683374498542940012311221752759148384496"
    ],
    [
      "0",
      "-489078092593881062443955136000000000000"
    ]
  ],
  "electronicRows": 189,
  "expandedDirectedEdges": 31680,
  "orbit": true
}
Rank2 generic exact control full and orbit match previous standalone interval (denominator differs harmlessly by factor2 relative previous checker):
{
  "interval": [
    "-10727600956580",
    "-10727600956579"
  ],
  "R": 2,
  "K": 91,
  "norm": "100000000001662406148",
  "hdiag": "-478781260182677429023876896",
  "ham": [
    "-107276009567575780949622582234542218179521559762697004312720152992000",
    "-107276009567575780949622582234542217488017039315596668246757301671456"
  ],
  "denom": "10000000000166240614800000000000000000000000000000000000000000000000",
  "groups": [
    [
      "304052",
      "-691504520447100336065962851320544"
    ],
    [
      "0",
      "-478781260182677429023876896000000"
    ]
  ],
  "electronicRows": 189,
  "expandedDirectedEdges": 31680,
  "orbit": true
}

## Frozen q / replay
Canonical q compression zigzag LEB128 then base64, 9 note chunks, readback exact equality verified. Manifest:
{
  "R": 3,
  "K": 455,
  "canonicalCount": 83863,
  "badCount": 6,
  "diff": 0,
  "codec": "zigzag unsigned LEB128 then base64",
  "bytes": 248442,
  "chars": 331256,
  "base64SHA256": "0a519b97ff31edd8c846f0882165ab110e2aec2107f5b060caaf7099f61615f5",
  "canonicalJSONSHA256": "c5059d38580fbc72acb8ebd6de4c4274eae270448b0dd1a28c8569c3ea90de72",
  "chunks": [
    {
      "i": 0,
      "p": "/agent_notes/p12_rank3_canonical_00_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 1,
      "p": "/agent_notes/p12_rank3_canonical_01_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 2,
      "p": "/agent_notes/p12_rank3_canonical_02_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 3,
      "p": "/agent_notes/p12_rank3_canonical_03_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 4,
      "p": "/agent_notes/p12_rank3_canonical_04_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 5,
      "p": "/agent_notes/p12_rank3_canonical_05_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 6,
      "p": "/agent_notes/p12_rank3_canonical_06_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 7,
      "p": "/agent_notes/p12_rank3_canonical_07_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 8,
      "p": "/agent_notes/p12_rank3_canonical_08_20261227.txt",
      "chars": 11256,
      "ok": true
    }
  ]
}
Files:
- /agent_notes/p12_signed_coherent_residual_20261227.js signed base/source and seed functions.
- /agent_notes/p12_rankR_numeric_20261227.js polyBasis, electronOrbP, polyLocal full-vector numeric proposal; only polyBasis and electronOrbP needed for exact.
- /agent_notes/p12_rankR_exact_20261227.js symPolyP and exactPoly.
- /agent_notes/p12_rankR_canonical_decode_20261227.js decodeCanonical(s,count), concatenate chunks listed in manifest, decode83863. symPolyP({R:3,canonical:decoded}) gives q exact Int32, K455 and badCount6. exactPoly([.538,.169,.049,.013],q,true) reproduces exact orbit receipt. exactPoly(...,false) full rows independent control. No numerical proposal premise.
- /agent_notes/p12_rankR_reduced_numeric_20261227.js optional more efficient weighted electronic representative Lanczos, not required to reproduce frozen q.
No registry/public edits; independent audit pending.

## Full physical row replay completed
All 4356 electronic rows and 31680 directed edges exact, no orbit weighting, same 1,981,980 polynomial coefficients. Exact norm, local H, exponent groups, numerator bounds and interval identical to189-representative proof:
{
  "interval": [
    "-10760735160579",
    "-10760735160578"
  ],
  "R": 3,
  "K": 455,
  "norm": "100000000005797305458",
  "hdiag": "-489078092593881062443955136",
  "ham": [
    "-107607351612019064116711874317599831304933787623406472049156821717499728000",
    "-107607351612019064116711874317599830621559289080466459737935068958351343504"
  ],
  "denom": "10000000000579730545800000000000000000000000000000000000000000000000000000",
  "groups": [
    [
      "304052",
      "-683374498542940012311221752759148384496"
    ],
    [
      "0",
      "-489078092593881062443955136000000000000"
    ]
  ],
  "electronicRows": 4356,
  "expandedDirectedEdges": 31680,
  "orbit": false
}
