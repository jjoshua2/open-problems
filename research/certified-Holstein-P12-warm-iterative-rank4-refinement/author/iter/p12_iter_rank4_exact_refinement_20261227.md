# P12 iterative warm selected rank4 follow-up (author exact, audit pending)
Same actual source and full oscillator proof as first warm R4 /agent_notes/p12_warm_rank4_exact_refinement_20261227.md, immutable first manifest03a748468200e2b36eb40383301f521ce598cfc0. Primary preregistered gain≥.004 and stretch within .002 of nominal passed by first exact U−10.786677361091. Optional second pass gate additional≥.002 t predeclared; final exact U−10.788619603198, gain .001942242107, narrowly misses optional gate by .000057757893 (retain this nonwin rather than rounding it to .002). Total gain .027884442620 vs validated rank3 U−10.760735160578, below source listed nominal SC-VAED−10.77 by .018619603198, below hypothetical lower rounding edge−10.775 by .013619603198. Deterministic variational upper below listed source comparator; no claim of exact ground equality or unlisted overall record. Prior L−12 unchanged, full interval width1.211380396802. Polarized S2 floor−10.44 implies separation≥.348619603198 (previous completed-square lower−10.464101615138 gives weaker .324517988060), unique singlet theorem unchanged; no S1 magnitude or phase/TDL claim.

## Iterative residual selection and convergence control
Start from first exact warm-selected R4 q (95% initial omitted rank4 residual, active95284 rep labels, physical2,187,516). Preserve every nonzero old coefficient support and all rank≤3. Compute residual into omitted R4 groups, choose additional groups by current squared residual weighted normalized representative basis, 95% tail coverage.
Second pass numeric controls:
{
  "e": -10.788619596605585,
  "R": 4,
  "K": 1820,
  "dim": 343980,
  "physical": 2932812,
  "active": 128058,
  "priorActive": 95284,
  "selectedGroups": 31574,
  "totalGroups": 242634,
  "coverage": 0.9500003225427145,
  "tail": 0.016387235088559566,
  "energyResidual": 0.016387265360909755,
  "E0": -10.786677361091959,
  "iters": 20,
  "bad": 24,
  "nonzero": 124386
}
First omitted residual .1475714933, after first selected R4 .0163872351 (89% reduction), after second .0017707025 (98.8% initial reduction). These are projected R4 residuals only, not full H² variance or rigorous gap; no lower claimed. Second added31574 stabilizer groups,32774 representative labels; active128058/343980=37.2% of cold full rank4, 2,932,812/7,927,920 full physical labels. It retains first support and grows only where current residual asks. 20 warm Lanczos iterations numeric E−10.788619596605585. Then same-support 16-iteration warm convergence polish (coverage0, no new groups) yielded numeric E−10.788619603198468, improvement ~6.6e−9 only. This shows selected subspace nearly converged while omitted rank4 residual dominates; exact optional .002 gate still fails. No third support extension performed. Total numerical iterations first24+second20+polish16=60, all comfortably inside 5-minute cap for numerical proposal; no calibrated wall-time speed claim (cold 100-iteration full rank4 incomplete stopped ~6min). Adaptive support size and residual capture are explicit, not inferred from timing.
Final polish control:
{
  "e": -10.788619603198468,
  "R": 4,
  "K": 1820,
  "dim": 343980,
  "physical": 2932812,
  "active": 128058,
  "priorActive": 128058,
  "selectedGroups": 0,
  "totalGroups": 211060,
  "coverage": 0,
  "tail": 0.0017707025012461879,
  "energyResidual": 0.0017707217832176971,
  "E0": -10.788619596605303,
  "iters": 16,
  "bad": 24,
  "nonzero": 124377
}

## Exact full oscillator overlap certificate
Same signed translation/spin-swap orbit raw monomial trial and profile p=(.538,.169,.049,.013) as first warm R4. q canonical335452, nonzero124377, bad conflicting stabilizer labels24. R4 K1820, full raw 7,927,920 labels (most high rank zero, all full oscillator coherent support), exact sign covariance. Same independent-validated graded raw oscillator overlap recurrence, all signed periodic electronic hopping terms and factorial metric. Exact receipt (orbit189 representatives, expanded31680 directed edges):
{
  "interval": [
    "-10788619603199",
    "-10788619603198"
  ],
  "R": 4,
  "K": 1820,
  "norm": "100000000009921933548",
  "hdiag": "-499095765579063549702921264",
  "ham": [
    "-107886196042688248163496780930361742981271163550774183169366920342766370422624000",
    "-107886196042688248163496780930361742306312864393747032231555460471890485986334432"
  ],
  "denom": "10000000000992193354800000000000000000000000000000000000000000000000000000000000",
  "groups": [
    [
      "304052",
      "-674958299157027150937811459870875884436289568"
    ],
    [
      "0",
      "-499095765579063549702921264000000000000000000"
    ]
  ],
  "electronicRows": 189,
  "expandedDirectedEdges": 31680,
  "orbit": true
}
Full-word 4356 electronic x replay in progress, no change to proof if orbit result independently certified. Candidate numerical proposal not used as premise; exact q codec readback verified all335452 values. Manifest:
{
  "R": 4,
  "K": 1820,
  "canonicalCount": 335452,
  "nonzero": 124377,
  "badCount": 24,
  "codec": "base64 of zigzag LEB128, token0 marks zero run followed by unsigned length",
  "bytes": 399937,
  "chars": 533252,
  "base64SHA256": "eea51e53f87279d7642bd27446d499352713d3a3f52901adff081f62f9dba80d",
  "canonicalJSONSHA256": "159d5f04abda57b811048d481d8b0286aefd598440c00c5312f9796d47251dbb",
  "chunks": [
    {
      "i": 0,
      "p": "/agent_notes/p12_iter_rank4_canonical_00_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 1,
      "p": "/agent_notes/p12_iter_rank4_canonical_01_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 2,
      "p": "/agent_notes/p12_iter_rank4_canonical_02_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 3,
      "p": "/agent_notes/p12_iter_rank4_canonical_03_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 4,
      "p": "/agent_notes/p12_iter_rank4_canonical_04_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 5,
      "p": "/agent_notes/p12_iter_rank4_canonical_05_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 6,
      "p": "/agent_notes/p12_iter_rank4_canonical_06_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 7,
      "p": "/agent_notes/p12_iter_rank4_canonical_07_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 8,
      "p": "/agent_notes/p12_iter_rank4_canonical_08_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 9,
      "p": "/agent_notes/p12_iter_rank4_canonical_09_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 10,
      "p": "/agent_notes/p12_iter_rank4_canonical_10_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 11,
      "p": "/agent_notes/p12_iter_rank4_canonical_11_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 12,
      "p": "/agent_notes/p12_iter_rank4_canonical_12_20261227.txt",
      "chars": 40000,
      "ok": true
    },
    {
      "i": 13,
      "p": "/agent_notes/p12_iter_rank4_canonical_13_20261227.txt",
      "chars": 13252,
      "ok": true
    }
  ]
}

Frozen replay:
- Base, polyBasis/electronOrbP, symPolyP/exactPoly, decodeZeroRunCanonical from first warm exact proof/manifest.
- /agent_notes/p12_warm_rank4_iterative_select_20261227.js numeric iterative proposal (optional).
- /agent_notes/p12_iter_rank4_canonical_manifest_20261227.json and14 chunks listed therein; concatenate, decodeZeroRunCanonical(s,335452), symPolyP({R:4,canonical:decoded}), exactPoly([.538,.169,.049,.013],q,true) reproduces receipt. false checks every physical electronic row, no orbit weights.
- First R4 q proof manifest03a748468200e2b36eb40383301f521ce598cfc0 retained as primary material result; final optional near-nonwin improves it but does not claim second gate pass.
No VM/GPU/public/index edits. Independent audit pending.

## Full physical row replay PASS
All4356 electronic rows and31680 directed edges exactly, same raw q; exact norm, local H, two exponent group numerators and outward interval identical to orbit weighting:
{
  "interval": [
    "-10788619603199",
    "-10788619603198"
  ],
  "R": 4,
  "K": 1820,
  "norm": "100000000009921933548",
  "hdiag": "-499095765579063549702921264",
  "ham": [
    "-107886196042688248163496780930361742981271163550774183169366920342766370422624000",
    "-107886196042688248163496780930361742306312864393747032231555460471890485986334432"
  ],
  "denom": "10000000000992193354800000000000000000000000000000000000000000000000000000000000",
  "groups": [
    [
      "304052",
      "-674958299157027150937811459870875884436289568"
    ],
    [
      "0",
      "-499095765579063549702921264000000000000000000"
    ]
  ],
  "electronicRows": 4356,
  "expandedDirectedEdges": 31680,
  "orbit": false
}
