# Independent PASS: P12 full-oscillator rank3 displaced polynomial refinement
Source raw blob 2348c933659dca22ddc45a0504273705883df334 re-fetched byte content; official prior source verification in rank2 audit package 40a88fed700d3713daf3418dc99c405ab85c18a1 and baseline theorem 93895327621e8c098e8ce03e4e886f36e696d816. Fresh official file fetch unavailable (404); do not claim live recertification. Actual pinned data: 12 P sites, t=w=g=1, Nup=Ndn=2, spinful, U=0, unshifted no zero point. Sign flip b→−b matches original source +g. Nominal SC-VAED −10.77, no sigma, rounded to two decimals, variational S0, not exact ground.
Independent checker uses BFS orbit generators rather than author's min scan. Decode 248442 bytes zigzag LEB128, 83863 canonical, one conflicting orbit 6 labels all forced zero, 1981980 physical labels, all 3963960 signed generator checks. Compared expanded q against author expansion, zero differences. Literal CAR independently derived by count of between occupied orbitals; directed 31680, 2640 positive seam. Electron rows grouped into 189 orbits of the exact signed translation and spin-exchange operators; total weights4356. Symmetry used only in explicit trial, not ground inference.
For degree≤3 monomial raw coefficients, factorial metric f_m=∏ m_i!, independent overlap from exp displacement factorization and adjoint: <Pα|Qβ>/exp(−d²/(2D²))=Σ_k f_k [P(z+d/D)]_k [Q(z−d/D)]_k. Direct subset enumeration per monomial (including binomial multiplicity), both polynomials lowered separately with ±d; multiply graded D powers to common denominator D^6. This is distinct from author's sequential lowering then raising. Computes all signed directed hopping contractions weighted by parent orbit multiplicity. Diagonal computed directly from displaced N plus linear ladder terms, factorial norm. Finite rank is only explicit trial; coherent functions lie in full oscillator operator domain, displacements preserve norm. No oscillator spectral truncation. Independent exact groups match author exactly, including full no-orbit author replay.
Independent exp interval range reduction x=e/(32D²), alternating odd25/even26 then four directed square intervals at 1e50. This encloses all exact exp−e/(2D²); sum signed groups, divide positive norm and outward 1e12. Exact receipt below. Compare prior exact trial interval [−10.746283623395,−10.746283623394]; new [−10.760735160579,−10.760735160578]. Strict true trial gain ≥.014451537183, upper endpoint improvement .014451537184. Both gate .01 and stretch U≤−10.760 pass. Nominal difference .009264839422 (rounded reported stronger); no new nominal energy record. With prior full L−12, ground interval [−12,−10.760735160578]. Existing unique S0/K0 proof unchanged; old S2 floor −10.464101615138 implies S2 separation≥.296633545440; independently registered stronger −10.44 if active implies≥.320735160578. No quantitative S1/global gap, new ground identity, phase or TDL claim. Standalone numerical reduced-rank improvement not certified; rank2 generic control not a competitor to prior combined rank2+coherent exact upper.
Replay: concatenate q/00.txt through q/08.txt exactly without separators; run node independent/verify.js <package-dir>. Checker entry includes assertions on exact expected receipts. Author replay available as source fragments; concat coherent_residual, rankR_numeric, rankR_exact, canonical_decode. No numerical proposal necessary.\n{
  "audit": {
    "bytes": 248442,
    "canonical": 83863,
    "bad": 6,
    "orbits": 83864,
    "checks": 3963960,
    "rows": 189,
    "edge": 31680,
    "posit": 2640,
    "norm": "100000000005797305458",
    "diag": "-489078092593881062443955136",
    "groups": [
      [
        "304052",
        "-683374498542940012311221752759148384496"
      ],
      [
        "0",
        "-489078092593881062443955136000000000000"
      ]
    ]
  },
  "interval": {
    "lo": "-107607351612019064116711874317599831058951716546547279911353070774678585471302903284273008",
    "hi": "-107607351612019064116711874317599831058951716546528828799892411394346182483978406277891616",
    "den": "10000000000579730545800000000000000000000000000000000000000000000000000000000000000000000",
    "interval": [
      "-10760735160579",
      "-10760735160578"
    ]
  },
  "author_q_diff": 0
}
