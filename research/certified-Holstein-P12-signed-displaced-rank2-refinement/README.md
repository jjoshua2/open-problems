# P12 signed periodic local displaced rank2 + coherent residual refinement (author follow-up, audit pending)
Same actual full-oscillator source and spin theorem as /agent_notes/p12_signed_coherent_spin_reflection_20261227.md. Primary gate already PASS at U−10.733175471403. Exact refined U−10.746283623394, further gain .013108151991 total; nominal SC-VAED−10.77 stronger by .023716376606. Stretch U≤−10.75 misses by .003716376606. No nominal record. Prior L−12 unchanged, full interval width 1.253716376606. S2 floor−10.464101615138 yields quantitative excitation gap≥.282182008256. Independent theorem uniqueness review continues, unaffected by finite refinement.

New χ = Σ_x|x>Σ_{|m|≤2} q_xm (b†−α_x)^m|α_x> on p1=(.538,.169,.049,.013), periodic indexing, raw integer coefficients; 4356×91=396396 physical displaced polynomial labels, full original Fock support. Numeric rank2 trial via signed translation/spin exchange symmetry only proposal. Electronic canonical 189 reps; each full polynomial label rotated with electronic translation, sign from seam crossing. Lanczos 80 iterations, started signed symmetric seed; exact integer raw coefficients obtained after divide by sqrt(m!), scale1e10, rounding; signed orbit projection confirmed zero differences from rounded vector. Compressed canonical 16796 coefficients, 6 conflicting-stabilizer labels forced zero, exact reconstructed all396396. No physical basis discarded from exact Rayleigh; symmetry only for trial. Numeric stand-alone−10.72760095658, exact U−10.727600956579, fails standalone improvement gate vs coherent residual. New Ψ=613154ψ1+71275Hψ1+193362ψ2+51993Hψ2−535881χ, rounded integer weights. Numeric mixed−10.746283623387, exact receipt:
{
  "interval": [
    "-10746283623395",
    "-10746283623394"
  ],
  "groupCounts": [
    1530,
    4113
  ],
  "norm": [
    "19999883590525973022475671581884592865326903448958019460263992230271253727694080000000",
    "19999883590525973022475671581884593113153882109462179277064206012153797100549120000000"
  ],
  "ham": [
    "-214924421498660222496036147262027619129805529877782188292534041688141085249544639129600000000",
    "-214924421498660222496036147262027616059408031655507163953299650371650312161570141516800000000"
  ],
  "maxE": 5090000,
  "count": 678672,
  "rank2Interval": [
    "-10727600956580",
    "-10727600956579"
  ],
  "rank2Norm": "100000000001662406148",
  "rank2Group": 2
}

Exact overlap and cross contraction are the O12 audited author approach transferred with explicit positive seam Hhop. See /agent_notes/o12_displaced_residual_refinement_20261227.md for derivation. In normalized displacement relative α, raw monomial metric m!, raising/lowering transform exp(-||δ||²/2) exp(δ a†)exp(-δ a). χ overlap transform exact with denominator2D⁴ for D=1000; χ local oscillator H diagonal/source polynomial matrix exact. Old linear polynomial at β transformed raw v0=c+p·β, v1=p. Applying H_x in β basis increases rank to2; exact cross overlap with χ. All 15840 undirected signed hopping edges including1320 positive seam; old signed Hψ incoming coefficient Hhop, cross hopping actual sign, exact group sums. Norm denominator 2D⁶, Ham2D⁸. Degree61 lower/60 upper exponential Taylor exact directed scale1e35, outward energy at1e12. 678672 signed cross contractions plus old coherent and χ exact terms. No physical rank cutoff lower, no approximate stochastic claim. Spin exchange even and translation K0 exactly; new upper independent of spin theorem.

Frozen replay:
- /agent_notes/p12_signed_coherent_residual_20261227.js same base and bounds and old q exact checker.
- /agent_notes/p12_signed_rank2_exact_20261227.js exact2, exactMixedRank2 uses proper seam signs and periodic profiles.
- /agent_notes/p12_signed_rank2_symmetry_20261227.js symRank2P, reconstruct rawQ from canonical array; supply {canonical: canonicalArray,K:91,pairs:lex all i≤j,0..11}, no proposal needed, outputs rawQ strings, badCount6, canonical length16796.
- /agent_notes/p12_signed_rank2_canonical_{0,1,2,3}_20261227.json four chunks each4199 decimal-string signed coefficients, start offsets0,4199,8398,12597. Read exact q, convert canonical array strings to Number if desired (safe all integer).
- Old frozen q chunks from prior proof same. oldPr=[{q:q1.map(v=>Number(v)/1e10)},{q:q2.map(...)}].
- Optional numeric proposal /agent_notes/p12_signed_rank2_proposal_20261227.js and /agent_notes/p12_signed_rank2_mix_numeric_20261227.js. Exact checker no floating candidate premise.
- Run exactMixedRank2([.538,.169,.049,.013],[.78,.09,.02,0],oldPr,decoded,[613154,71275,193362,51993,-535881]) and match receipt. Signed stabilizer and raw coefficients included; verify symRank2P reconstruction independent. No registry/public edits.
