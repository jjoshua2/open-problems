# Actual 24-site periodic Kitaev complete physical first-level identity and multiplicity (author)
2026-12-27. Predeclared to parent: actual honeycomb-3x4_24_P_K-1 primary, honeycomb-hex24_24_P_K-1 heldout, first physical gap width ≤1e−4 RAW Pauli total and exact flux/Wilson/matter classification/multiplicity only if strict; both passed with width <1e−8. Different finite frustrated model from J1J2/tV previous work. Reusable mechanism combines exact sector projection/parity, signed finite matrix characteristic inertia/real-root counting, and exhaustive projected level multiplicity. No numerical eigenvalue assumptions, no physical cutoff. Author proof pending independent reviewer. Hosted JS only, no registry/index/public refs or VM/GPU.

Actual sources pin/live readback exact official 8f93cdc52874c5da118c520485f6ce9b5d2eda16: rect b42a0bb7eb48e92fc933a87725505d604d0f6776; hex ba50e288afd8d18e956873a3d472b2d5419b5f49, periodic N24, K=-1,J=Γ=0. Physical H=-Σ S_i^α S_j^α, spin S=σ/2, raw QMBL Pauli total=4 physical total, divide by4N for physical/site. Actual geometry prior independent audit cf4719b5f5f3f827b5911a08c183ce5360ace34e confirmed primary Kurita et al arXiv1411.5198v2 Fig1(a,b) 36 colored bonds, hex quotient periods (2,2),(-2,4), rect (3,0),(0,4). Prior exact README40519b4b856dc69a4aa028e586cdce93dba7852e established raw ground intervals rect[−19.091785323,−19.091785321], hex[−19.057193435,−19.057193434], vortex-sector gaps≥.2694815/.1335598, unique rect surviving Wilson mask, hex three possible Wilson masks but explicitly no exact topological degeneracy or full first excitation gap. Retain stronger prior ground intervals, no ground-energy record/new nominal priority claim. Credit original exact Kitaev and Pedrocchi–Chesi–Loss/Zschocke–Vojta projection; our result is exact finite spectrum certificate and gauge-class classification, not novelty of free Majorana method.

## Results (RAW Pauli total unless explicitly physical)
Rect3x4:
- Unique ground state, flux-free Wilson class mask5002 in own tree gauge, explicit winding products (−,+).
- Exactly one first-excited physical eigenvector, different flux-free Wilson mask5194, products (−,−), matter vacuum (no occupied positive singular modes). E0 raw [−19.0917853236,−19.0917853208], E1 [−18.9869990568,−18.9869990544], gap [0.1047862640,0.1047862692] raw = [0.0261965660,0.0261965673] physical. Vortex-only gap not actual first gap.
- Second distinct excited level exactly12 physical eigenvectors, each in distinct two-vortex class, no occupied matter modes; raw gap from ground [.2697488061,.2697488116], separated from first by ≥.1649625397.
Hex24 heldout:
- **Exactly three physical ground eigenvectors**, each flux-free and in distinct Wilson class mask860,2110,2914, with exact common characteristic polynomial and accessible matter vacuum. Explicit winding products (−,−),(+,−),(−,+), excludes (+,+). Exact equality of energy, not merely overlapping intervals or topological phase.
- Exactly three first-excited physical eigenvectors, masks2988,3418,7039 each has 4 actual plaquette vortices, exact common polynomial and accessible matter vacuum. E0 [−19.0571934360,−19.0571934334], E1 [−18.9233534120,−18.9233534100], gap [0.1338400214,0.1338400260] raw = [0.03346000535,0.03346000650] physical. First level means smallest energy strictly above the exactly degenerate ground, not E_(ordered index1)−E0 (that is zero).
- Second distinct excited level exactly36 physical eigenvectors in distinct two-vortex classes, no occupied matter modes; raw gap [.2043134198,.2043134251], separated from first by ≥.0704733964.
All multiplicities exact within physical 2^24 Hilbert. Not count of spin multiplets (Kitaev anisotropic not SU2), spin-selection rules, experimentally accessible local excitations, exact topological protection, phase/TDL claim. Wilson product convention is specified path product, not assuming equality with paper axis/sign convention.

## Independent gauge geometry, parity and projection
Construct quotient integer cells by residues rect x mod3,y mod4; hex 4x+2y mod12,−2x+2y mod12 (inverse det12 matrix). A(x,y)→B(x−1,y) x, B(x,y−1) y, B(x,y) z, 36 distinct colored edges, connected. A-first/B-second site order, BFS spanning tree from site0, 23 edges, 13 chords. Exhaust 8192 masks with tree u=+1, chord ±1. Any gauge assignment equivalent by propagating gauge signs along tree; residual global sign fixes all bonds, so unique representatives. All12 independent explicit six-edge plaquette loops, every edge in exactly two faces, four zero-flux masks as expected, 8188 other masks. Winding paths from A(0,0) move by unit cell via z+x or z+y edges (reverse for negative direction), exact path edge ID list in receipts. Wilson sign products invariant under local gauge and distinguish four zero-flux classes. In nonzero flux fields winding depends on path choice. 
At site four Majoranas local order b^x,b^y,b^z,c, local physical D_i=b^x b^y b^z c=+1, σ=i b^α c. Gauge u=i b_A b_B, raw K=-1 gives +u i c_A c_B. Reorder all local Majoranas to 36 gauge pairs plus12 matter pairs, inversion parity signs rect−,hex+ (1683/1742 inversions), D_all=sign ∏u ∏p_i with p_i=i c_A c_B because 48 factors i^(-1) multiply +1. Separate literal Clifford multiplication with bit-anticommutation verifies 36 bond signs,12 W∏D_plaquette=∏u signs and global D parity each. This independently checks orientation conventions, not infer parity from E.
Physical projection P=∏(1+D_i)/2. Within a fixed u sector, any product of proper nonempty D subset flips at least one edge (connected graph), hence matrix element between fixed-u vectors vanishes; product all D acts ±1 on matter-parity sector. Thus inner products of P on D_all=+1 sector are exactly 2^(1−24) times original inner products, injective, H commutes P, and D_all=−1 projected vectors vanish. Different gauge classes orthogonal after projection; spanning full extended space and projecting surjects to physical spin Hilbert, so one physical copy per allowed matter occupation in each gauge class, not gauge-orbit multiplicity factor. 
B real signed bipartite 12×12 (u weights) and matter H=Σ B_ij i c_Ai c_Bj. SVD real B=U diag(s_i) V^T, s_i≥0. Rotated Majoranas canonical; H=Σ s_i p'_i, eigenvalues p'_i=±1 (12 independent fermionic bits). Energy −Σs_i+2Σoccupied s_i. If B nonsingular, ∏p_i=sgn detB ∏p'_i, and n12 even gives ∏p'_i=(-1)^#occupied. Physical parity target sign ∏u: allowed occupation parity sign = geomSign·prod(u)·sgn detB. If B singular, orientation sign not determined but at least one zero fermion bit; for any nonzero occupation pattern, exactly half zero-bit assignments satisfy whichever required parity. Choosing even total occupation gives identical physical spectral counts (zero flips change parity at zero energy). Each gauge class has exactly2048 allowed patterns; total8192×2048=2^24 physical states, exact enumeration guard per group. No matter zero mode multiplicity assumed away.

## Exact characteristic spectrum and repeated roots
For every gauge class B^TB integer symmetric PSD, row/column of B at most3 abs norm, operator norm≤3 so eigenvalues B^TB≤9. Characteristic polynomial computed by exact integer Newton traces: tr(A^k), k1..12 with integer matrix products, safe Number integer guards on every product/sum (also mathematical bound |A^k_ij|≤9^k≤9^12<2^53; A entries ≤3), traces exact; Newton c_j=−Σ c_{j−i}tr(A^i)/j using BigInt and exact divisibility. Bareiss det B with row pivot nonzero, exact divisions and product guards; Hadamard minors bound ≤3^6, all arithmetic safe. Guard constant polynomial det(B)^2 (12 even). Group by exact full characteristic coefficient vector AND physical parity (singular orientation flagged 2). 447 rect and124 hex groups, 447/124 different polynomials (parity same for each group); every8192 class stored. Alternate author control: for each group representative direct BigInt Bareiss determinant det(tI−B^TB) at t=−1,0,1,5,10, all2855 exactly match polynomial. Fresh complete gauge sweep with explicit per-product guards byte-identical to prior run. Equality between different gauge classes follows identical polynomial and parity, not approximate eigenvalues.

For rational t=m/1e10 count roots relative to t using exact coefficients q(y)=D^12 p((m+y)/D), D=1e10. Horner polynomial expansion exact BigInt. For real-rooted polynomial, Descartes sign variation after shift exactly=#positive shifted roots (multiplicity): Descartes gives upper for positive and negative (use q(-y)); after zero factors removed their sign variations sum at most degree and all roots are real, so both inequalities equal. Zero multiplicity count trailing ascending zero coefficients; then #<,#≤ t exact. Numerical Jacobi symmetric eigenvalue proposes rational root bracket only; every root bracket independently exact count, expand until valid. If endpoint root exact and covers kth eigen, use exact endpoint. Identify zero roots at t=0 exactly. For repeated roots, squarefree part p/gcd(p,p') computed by exact primitive pseudo-Euclidean remainder then exact polynomial division; verifies each merged overlapping root interval contains exactly one distinct root, and original count matches claimed multiplicity/previous rank. All 12 root ranks in every group certified; 31204 rect/7812 hex exact shifted count checks. No unverified overlap treated as equality. Convert nonnegative squared-root ticks [l,u]/D to singular intervals by integer bisection sqrt on floor(l S²/D), ceil(u S²/D), S=1e10; ceil upper root, floor lower, exact outward, zero roots exact.

## Complete physical level count (not just lowest trace)
For each exact polynomial+parity group, iterate each cluster of equal roots multiplicity m, choose j=0..m occupation count, combinatorial weight C(m,j). Accumulate exact signed energy interval via (2j−m)*sqrt interval, coefficient sign correct. Apply parity filter (even chosen for zero-mode groups as justified), aggregate zero-cluster signatures to count physical multiplicity. Check total patterns per group2048, multiply by exact gauge count. For each group retain its 16 smallest lower-endpoint signatures and certified minimum lower among omitted; total omitted lower rect −14.2260116630, hex−14.2389409179, safely above second distinct candidates around−18.8. Thus no omitted signature could compete. Across groups find minimum upper and all signatures whose lower≤it, exactly one distinct exact polynomial/occupation signature each for ground, first and second after deleting proven prior signatures; strict exclusion of all others follows. Within signature all gauge classes have exact same polynomial and parity, equal matter multiset (ground/first/second all zero positive occupations), hence exact level equality; multiplicities = allowed pattern count×classes, no numerical degeneracy guesses. Count 16,777,216 physical vectors each entire spin Hilbert. Group and level archive below including all class masks/flux/det and polynomial/root-cluster receipts, raw tick scale1e10.
Scoped controls: dropping physical parity happens to give same lowest two levels in both these cases, but gives wrong state count 2^25 and wrong same-gauge first matter cost: rect ground one-flip raw ≈2 is unphysical, actual allowed smallest two-flip≈4; hex one≈1.464101615 is unphysical, two≈2.928203230. Both larger than true first gauge gap. Vortex-only lower would miss rect flux-free Wilson first; prior vortex gap is still valid for vortex classes. No claim general projection irrelevant. 

## Receipts
Source exact [{"id":"honeycomb-3x4_24_P_K-1","ref":"8f93cdc52874c5da118c520485f6ce9b5d2eda16","sha":"b42a0bb7eb48e92fc933a87725505d604d0f6776","params":{"K":-1,"J":0,"Gamma":0}},{"id":"honeycomb-3x4_24_P_K-1","ref":"main","sha":"b42a0bb7eb48e92fc933a87725505d604d0f6776","params":{"K":-1,"J":0,"Gamma":0}},{"id":"honeycomb-hex24_24_P_K-1","ref":"8f93cdc52874c5da118c520485f6ce9b5d2eda16","sha":"ba50e288afd8d18e956873a3d472b2d5419b5f49","params":{"K":-1,"J":0,"Gamma":0}},{"id":"honeycomb-hex24_24_P_K-1","ref":"main","sha":"ba50e288afd8d18e956873a3d472b2d5419b5f49","params":{"K":-1,"J":0,"Gamma":0}}]
Prior archive author40519b4b856dc69a4aa028e586cdce93dba7852e, independent cf4719b5f5f3f827b5911a08c183ce5360ace34e, figure-hex24 graph proof9246792400571379214e2e8cbe4e40d054d4f523.
Summary [
  {
    "kind": "rect",
    "rawGap": [
      "1047862640",
      "1047862692"
    ],
    "rawGapDecimal": [
      0.104786264,
      0.1047862692
    ],
    "physicalGap": [
      0.026196566,
      0.0261965673
    ],
    "firstToSecondMin": "1649625397",
    "groundDeg": "1",
    "firstDeg": "1",
    "groundClasses": [
      {
        "mask": 5002,
        "flux": 0,
        "det": -91
      }
    ],
    "firstClasses": [
      {
        "mask": 5194,
        "flux": 0,
        "det": 73,
        "vortices": 0
      }
    ],
    "gpoly": [
      "1",
      "-36",
      "558",
      "-4900",
      "27063",
      "-99000",
      "246660",
      "-423864",
      "501615",
      "-401188",
      "207054",
      "-62244",
      "8281"
    ],
    "poly": [
      "1",
      "-36",
      "558",
      "-4900",
      "27027",
      "-98280",
      "241116",
      "-402408",
      "455139",
      "-342148",
      "163278",
      "-44676",
      "5329"
    ]
  },
  {
    "kind": "hex",
    "rawGap": [
      "1338400214",
      "1338400260"
    ],
    "rawGapDecimal": [
      0.1338400214,
      0.133840026
    ],
    "physicalGap": [
      0.03346000535,
      0.0334600065
    ],
    "firstToSecondMin": "704733964",
    "groundDeg": "3",
    "firstDeg": "3",
    "groundClasses": [
      {
        "mask": 860,
        "flux": 0,
        "det": 80
      },
      {
        "mask": 2110,
        "flux": 0,
        "det": 80
      },
      {
        "mask": 2914,
        "flux": 0,
        "det": 80
      }
    ],
    "firstClasses": [
      {
        "mask": 2988,
        "flux": 2322,
        "det": -64,
        "vortices": 4
      },
      {
        "mask": 3418,
        "flux": 612,
        "det": -64,
        "vortices": 4
      },
      {
        "mask": 7039,
        "flux": 1161,
        "det": -64,
        "vortices": 4
      }
    ],
    "gpoly": [
      "1",
      "-36",
      "558",
      "-4908",
      "27225",
      "-100248",
      "251296",
      "-432288",
      "506592",
      "-394368",
      "193536",
      "-53760",
      "6400"
    ],
    "poly": [
      "1",
      "-36",
      "558",
      "-4892",
      "26865",
      "-96984",
      "235608",
      "-387936",
      "429840",
      "-313088",
      "142848",
      "-36864",
      "4096"
    ]
  }
]
Clifford/winding [
  {
    "globalD": true,
    "bondChecks": 36,
    "plaquetteChecks": 12,
    "faces": [
      {
        "ids": [
          2,
          3,
          4,
          32,
          30,
          1
        ],
        "vertices": [
          0,
          1,
          10,
          12,
          21,
          22
        ]
      },
      {
        "ids": [
          5,
          6,
          7,
          35,
          33,
          4
        ],
        "vertices": [
          1,
          2,
          11,
          13,
          22,
          23
        ]
      },
      {
        "ids": [
          8,
          0,
          1,
          29,
          27,
          7
        ],
        "vertices": [
          0,
          2,
          9,
          14,
          21,
          23
        ]
      },
      {
        "ids": [
          11,
          12,
          13,
          5,
          3,
          10
        ],
        "vertices": [
          1,
          3,
          4,
          12,
          13,
          15
        ]
      },
      {
        "ids": [
          14,
          15,
          16,
          8,
          6,
          13
        ],
        "vertices": [
          2,
          4,
          5,
          13,
          14,
          16
        ]
      },
      {
        "ids": [
          17,
          9,
          10,
          2,
          0,
          16
        ],
        "vertices": [
          0,
          3,
          5,
          12,
          14,
          17
        ]
      },
      {
        "ids": [
          20,
          21,
          22,
          14,
          12,
          19
        ],
        "vertices": [
          4,
          6,
          7,
          15,
          16,
          18
        ]
      },
      {
        "ids": [
          23,
          24,
          25,
          17,
          15,
          22
        ],
        "vertices": [
          5,
          7,
          8,
          16,
          17,
          19
        ]
      },
      {
        "ids": [
          26,
          18,
          19,
          11,
          9,
          25
        ],
        "vertices": [
          3,
          6,
          8,
          15,
          17,
          20
        ]
      },
      {
        "ids": [
          29,
          30,
          31,
          23,
          21,
          28
        ],
        "vertices": [
          7,
          9,
          10,
          18,
          19,
          21
        ]
      },
      {
        "ids": [
          32,
          33,
          34,
          26,
          24,
          31
        ],
        "vertices": [
          8,
          10,
          11,
          19,
          20,
          22
        ]
      },
      {
        "ids": [
          35,
          27,
          28,
          20,
          18,
          34
        ],
        "vertices": [
          6,
          9,
          11,
          18,
          20,
          23
        ]
      }
    ],
    "periods": [
      [
        3,
        0
      ],
      [
        0,
        4
      ]
    ],
    "paths": [
      [
        2,
        3,
        5,
        6,
        8,
        0
      ],
      [
        2,
        10,
        11,
        19,
        20,
        28,
        29,
        1
      ]
    ],
    "zeroFlux": [
      [
        0,
        [
          1,
          1
        ]
      ],
      [
        1984,
        [
          1,
          -1
        ]
      ],
      [
        5002,
        [
          -1,
          1
        ]
      ],
      [
        5194,
        [
          -1,
          -1
        ]
      ]
    ],
    "ground": [
      [
        5002,
        [
          -1,
          1
        ]
      ]
    ],
    "first": [
      [
        5194,
        [
          -1,
          -1
        ]
      ]
    ]
  },
  {
    "globalD": true,
    "bondChecks": 36,
    "plaquetteChecks": 12,
    "faces": [
      {
        "ids": [
          2,
          3,
          4,
          29,
          27,
          1
        ],
        "vertices": [
          0,
          1,
          9,
          12,
          20,
          21
        ]
      },
      {
        "ids": [
          5,
          6,
          7,
          32,
          30,
          4
        ],
        "vertices": [
          1,
          2,
          10,
          13,
          21,
          22
        ]
      },
      {
        "ids": [
          8,
          9,
          10,
          35,
          33,
          7
        ],
        "vertices": [
          2,
          3,
          11,
          14,
          22,
          23
        ]
      },
      {
        "ids": [
          11,
          12,
          13,
          20,
          18,
          10
        ],
        "vertices": [
          3,
          4,
          6,
          15,
          18,
          23
        ]
      },
      {
        "ids": [
          14,
          15,
          16,
          23,
          21,
          13
        ],
        "vertices": [
          4,
          5,
          7,
          16,
          18,
          19
        ]
      },
      {
        "ids": [
          17,
          0,
          1,
          26,
          24,
          16
        ],
        "vertices": [
          0,
          5,
          8,
          17,
          19,
          20
        ]
      },
      {
        "ids": [
          20,
          21,
          22,
          5,
          3,
          19
        ],
        "vertices": [
          1,
          6,
          7,
          12,
          13,
          18
        ]
      },
      {
        "ids": [
          23,
          24,
          25,
          8,
          6,
          22
        ],
        "vertices": [
          2,
          7,
          8,
          13,
          14,
          19
        ]
      },
      {
        "ids": [
          26,
          27,
          28,
          11,
          9,
          25
        ],
        "vertices": [
          3,
          8,
          9,
          14,
          15,
          20
        ]
      },
      {
        "ids": [
          29,
          30,
          31,
          14,
          12,
          28
        ],
        "vertices": [
          4,
          9,
          10,
          15,
          16,
          21
        ]
      },
      {
        "ids": [
          32,
          33,
          34,
          17,
          15,
          31
        ],
        "vertices": [
          5,
          10,
          11,
          16,
          17,
          22
        ]
      },
      {
        "ids": [
          35,
          18,
          19,
          2,
          0,
          34
        ],
        "vertices": [
          0,
          6,
          11,
          12,
          17,
          23
        ]
      }
    ],
    "periods": [
      [
        2,
        2
      ],
      [
        -2,
        4
      ]
    ],
    "paths": [
      [
        2,
        3,
        5,
        6,
        8,
        25,
        26,
        1
      ],
      [
        0,
        17,
        15,
        14,
        14,
        31,
        32,
        7,
        8,
        25,
        26,
        1
      ]
    ],
    "zeroFlux": [
      [
        0,
        [
          1,
          1
        ]
      ],
      [
        860,
        [
          -1,
          -1
        ]
      ],
      [
        2110,
        [
          1,
          -1
        ]
      ],
      [
        2914,
        [
          -1,
          1
        ]
      ]
    ],
    "ground": [
      [
        860,
        [
          -1,
          -1
        ]
      ],
      [
        2110,
        [
          1,
          -1
        ]
      ],
      [
        2914,
        [
          -1,
          1
        ]
      ]
    ],
    "first": [
      [
        2988,
        [
          -1,
          -1
        ]
      ],
      [
        3418,
        [
          -1,
          1
        ]
      ],
      [
        7039,
        [
          1,
          1
        ]
      ]
    ]
  }
]
Polynomial control [{"checks":2235,"groups":447,"points":[-1,0,1,5,10]},{"checks":620,"groups":124,"points":[-1,0,1,5,10]}]
Unphysical control [{"single":["19999999996","20000000002"],"physicalPair":["39999999992","40000000004"],"mults":["6","2","2","2"]},{"single":["14641016148","14641016154"],"physicalPair":["29282032296","29282032308"],"mults":["2","2","4","2","2"]}]
Full reproduction source code and grouped exact data in detached artifact manifest; no refs/index edits. 
