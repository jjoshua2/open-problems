# Independent FULL PASS — TFI nested Hamming-rank transfer, 2026-12-27

Independent audit of frozen author packet ../README.md. No VM or GPU, no registry or external issue mutation. All independent algorithms below are hosted JS. No literature novelty claim.

## Scope and exact energy anchors
Fresh official and user fork main data for all six cells, 12 source blobs, independently checked model TFIsing, lattice square, L² sites, open boundary, field h, IDs and all source raw nominal rows; exact SHA matches author for every source. Pauli Hamiltonian H=-ΣNN ZZ−hΣX with no constant (actual official 21×21 source explicitly records Pauli and open square). Independent source audit JSON below. Existing independent U proof read and current exact upper registry (blob d561c0e98706d84e9916b8eeefc83716ce91515c) mutually consistent: O144 h4 -593.301773275613 and h2.5 -391.188279325350 (prior independent review blob 5e63af0f0918786de8571b920e22844dce02b698); O121 h4/h3.5 -498.571204194602/-440.510254256853 (independent review blobs 7ccd29ad38bc4be7df9432a331b8bde342242356, acc3d53e6c3ce04663b99c163b804128dba1c312); O64 h3 -202.492375512896 (independent review eef617a1c8d3b95955fbf044bae6190383425ffe). Prior verified contractions inherited, no reoptimization or nominal energy premise. Source raw nominal PEPS stronger than new O441 tile. O441 no dedicated stronger U in checked register. 

New 7×7 tile exactly replayed by **one-site frontier update** (bit at column x records preceding row until overwritten, left records current row; each old-neighbor edge inserted exactly once). Unlike authors’ full-column DP, sums only two choices per updated bit, all 49 holes individually. Exact Z, aligned moment G, ordered flip moment X, H=84Z−2G−4X and U=ceil12(9H/Z) match author byte-for-byte; all 10 D4 hole orbit multiplicities and all 49 individual values match. L2/L3 literal full-spin amplitude/edge count separately pass all hole and no-hole tests. Tile amplitudes invariant under global Z-spin inversion, hence each <Z_i>=0; intertile ZZ expectation factors to zero in product so nine tiles actual 21² variational U -1812.433242689721 total (approximately -4.10982594714/site). No optimizer or ground energy assertion.

## Mathematical audit
In Z basis negative -h single-spin hops connect all 2^N configurations for h>0, irreducible nonnegative shifted matrix implies unique strictly positive ground. Global spin inversion permutes basis, commutes, positive simple ground eigenvalue +1. In X basis rank r is number of -1 X eigenvalues. Literal bond flip changes r by ±2 or0 and even parity preserved, so only even r ground support. The eigenrow on r≤k gives for positive g=L_k-U
|| (P_k H P_k-E)P_k ψ ||² ≥g²p_k and its coupling to complement bounded by b²(p_{k+2}-p_k), because only r=k+2 connects to cut. Rearrange p_k≤b²/(b²+g²)p_{k+2}. Multiplying from k to K is exact nested same-state inequality, not independence; p_{K+2}≤1. Failure of g gate does not prove larger-cut exclusion impossible. No finite-T or arbitrary eigenstate assertion outside even sector with E≤U; actual unique ground can be chosen normalized even. Ground mixture case by linearity.

Same-rank row absolute sum c(S) is number crossing edges, bounded 4r. Rank-up addition bipartite row/column counts bound ||K_r||²≤B*mbar(r+2). Square graph internal m≤2r-ceil(2sqrt r) follows nonempty row/column counts R,C and RC≥r, l−1 maximum within each row/column even if disconnected. K_r K_rᵀ nonnegative; row sum =Σ_{disjoint edges e}m(S∪e). Independent decomposition m(S∪e)=m+1+a_i+a_j for e=(i,j), d=m*2+c, gives exact (B−d+m)(m+1)+Σ outside a_i(deg_i−a_i). General bound B(m+1)+4(4r−2m), nondecreasing in m when B≥8. Rank2 adjacent: no square triangles, m=1; second term≤3(d−2), row≤2B+d−4≤2B+4. Nonadjacent m=0 second≤3d ⇒ row≤B+2d≤B+16≤2B+4 for B≥12. These are row-norm upper bounds, no claim spectral norm equals row maxima. All literal masks 3×3 and 4×4 reconstructed and direct edge flips checked, independent all 116,592 rank-two pair rows over L8,11,12,21 reproduce maxima; exact same edge row/cross compression code and integer ceil-square arithmetic replayed below.

For compressed ranks form bound on norm vector via Cauchy, diagonal -hN+(2h−4)r and offdiag negative sqrt(beta²), with beta² upper verified. Independent reduced **rational Schur-pivot** recursion (not determinant recurrence) tracks positive pivots a−b²/p, no square roots or float except displaying exact ceiling scaled outputs. Each X minimal sufficient integer: X passes, X−1 fails, next-cut g gate fails, all primary/coarse/intermediate exact author rows bit-identical. Strict primary O441 h4 and exploratory O144 h2.5 zero-rank gains >=10%; four other zero-rank improvements fail preregistered material gate, preserve as nonwins for that comparison. All six have strict radius2 upper. No inference of true overlap value, macroscopic phase, ground energy improvement except first dedicated variational O441 U, or first excitation gap.

## Compatible-volume extension FULL PASS
Use all L=7m open squares, t(weight)=1/40, h=4 and tile product. Exact (-196Z-H)*1000−109*49Z >0 (receipt below) gives energy deficit >.109 N for every compatible N. On the retained even basis r≤k, similarity by weights t^(r/2) turns row subtraction into c+m/t+(B-c-m)t (removing outside edges cannot worsen). As c+2m=d_S≤4r and (1/t−t)/2≥1−t, row lower −4N−Bt+[8−2(1/t−t)]r≥−4N−N/20−(1439/20)k. Gershgorin valid despite similar matrix nonsymmetric since real spectrum inherited from symmetric compression. k≤N/2048 gives gap≥(.109−.05−1439/(20*2048))N>.02N; exact integer guard 158440 when subtract .02 and multiply by 1000*20*2048. b²≤B*mbar(k+2)≤4N(k+2)≤3N²/1024 for N≥8192; q≤1875/2131<.9 by exact cross difference 1875*10−2131*9=−429. k0=2 floor(N/8192), K=2 floor(N/4096), inclusive cuts count floor(N/4096)−floor(N/8192)+1≥floor(N/8192). Thus P(r≤N/4096)≤(.9)^floor(N/8192) in actual compatible finite grounds, N≥8192. liminf <r>/N≥1/4096, limsup mean X≤1−1/2048 in this open sequence. No phase classification, no arbitrary boundary/finite temperature claims. Independent exact tile test positive difference 42563158786738597562757360248874581600102000814279085069790564500237077928991924515799054825408766945472348286503295845363900720555914591446211937810137273797866556152343750.

## Source receipt
[
  {
    "id": "square_441_O_4",
    "repo": "quantum-many-body-leaderboard/quantum-many-body-leaderboard",
    "sha": "2bdf9cc66b49ffe74f2db9f97170eb1ba0ee3373",
    "nominal": [
      -1819.94085,
      -1819.98054,
      -1819.98054
    ]
  },
  {
    "id": "square_144_O_4",
    "repo": "quantum-many-body-leaderboard/quantum-many-body-leaderboard",
    "sha": "d89bed65ba94c10ec92ac820be2d2ab533ff59b3",
    "nominal": [
      -593.500599999,
      -593.4953,
      -593.4719,
      -593.53890192,
      -593.5388976,
      -593.53632,
      -593.53892352,
      -593.5387536
    ]
  },
  {
    "id": "square_121_O_4",
    "repo": "quantum-many-body-leaderboard/quantum-many-body-leaderboard",
    "sha": "b639c373edcddfd66c67e82d04a02e5f3413774a",
    "nominal": [
      -498.59744,
      -498.60591,
      -498.60591
    ]
  },
  {
    "id": "square_121_O_3.5",
    "repo": "quantum-many-body-leaderboard/quantum-many-body-leaderboard",
    "sha": "bb3dea3de1e1cd186aa0b25ae1fcc0061ee15191",
    "nominal": [
      -440.55737,
      -440.58036,
      -440.58036
    ]
  },
  {
    "id": "square_64_O_3",
    "repo": "quantum-many-body-leaderboard/quantum-many-body-leaderboard",
    "sha": "5127dd95ef41072cbc31c09ef174b7ed650f3f31",
    "nominal": [
      -202.423,
      -202.4597,
      -202.5077,
      -201.4058,
      -201.7627,
      -201.5256,
      -200.9939,
      -201.7624,
      -200.8296,
      -200.679,
      -201.5419,
      -202.3941
    ]
  },
  {
    "id": "square_144_O_2.5",
    "repo": "quantum-many-body-leaderboard/quantum-many-body-leaderboard",
    "sha": "617a216c6095610cd1fbedd1b90cf4b6ebc1aa86",
    "nominal": [
      -395.66232,
      -395.6544
    ]
  },
  {
    "id": "square_441_O_4",
    "repo": "jjoshua2/quantum-many-body-leaderboard",
    "sha": "2bdf9cc66b49ffe74f2db9f97170eb1ba0ee3373",
    "nominal": [
      -1819.94085,
      -1819.98054,
      -1819.98054
    ]
  },
  {
    "id": "square_144_O_4",
    "repo": "jjoshua2/quantum-many-body-leaderboard",
    "sha": "d89bed65ba94c10ec92ac820be2d2ab533ff59b3",
    "nominal": [
      -593.500599999,
      -593.4953,
      -593.4719,
      -593.53890192,
      -593.5388976,
      -593.53632,
      -593.53892352,
      -593.5387536
    ]
  },
  {
    "id": "square_121_O_4",
    "repo": "jjoshua2/quantum-many-body-leaderboard",
    "sha": "b639c373edcddfd66c67e82d04a02e5f3413774a",
    "nominal": [
      -498.59744,
      -498.60591,
      -498.60591
    ]
  },
  {
    "id": "square_121_O_3.5",
    "repo": "jjoshua2/quantum-many-body-leaderboard",
    "sha": "bb3dea3de1e1cd186aa0b25ae1fcc0061ee15191",
    "nominal": [
      -440.55737,
      -440.58036,
      -440.58036
    ]
  },
  {
    "id": "square_64_O_3",
    "repo": "jjoshua2/quantum-many-body-leaderboard",
    "sha": "5127dd95ef41072cbc31c09ef174b7ed650f3f31",
    "nominal": [
      -202.423,
      -202.4597,
      -202.5077,
      -201.4058,
      -201.7627,
      -201.5256,
      -200.9939,
      -201.7624,
      -200.8296,
      -200.679,
      -201.5419,
      -202.3941
    ]
  },
  {
    "id": "square_144_O_2.5",
    "repo": "jjoshua2/quantum-many-body-leaderboard",
    "sha": "617a216c6095610cd1fbedd1b90cf4b6ebc1aa86",
    "nominal": [
      -395.66232,
      -395.6544
    ]
  }
]

## Independently reconstructed results
Primary:
[
  {
    "name": "O441h4 tile",
    "N": 441,
    "B": "840",
    "delta": "48433242689721",
    "rows": [
      {
        "k": 0,
        "x": "0",
        "g": "48433242689721",
        "B2": "840",
        "p1": 0.263671774055,
        "pnest": 0.197673716595
      },
      {
        "k": 2,
        "x": "25257477676656",
        "g": "23175765013065",
        "B2": "1684",
        "p1": 0.758177392067,
        "pnest": 0.749696160325
      },
      {
        "k": 4,
        "x": "41513982670365",
        "g": "6919260019356",
        "B2": "4232",
        "p1": 0.988813657818,
        "pnest": 0.988813657818
      }
    ]
  },
  {
    "name": "O144h4",
    "N": 144,
    "B": "264",
    "delta": "17301773275613",
    "rows": [
      {
        "k": 0,
        "x": "0",
        "g": "17301773275613",
        "B2": "264",
        "p1": 0.468624058549,
        "pnest": 0.45093269991
      },
      {
        "k": 2,
        "x": "12733200530682",
        "g": "4568572744931",
        "B2": "532",
        "p1": 0.962248291961,
        "pnest": 0.962248291961
      }
    ]
  },
  {
    "name": "O121h4",
    "N": 121,
    "B": "220",
    "delta": "14571204194602",
    "rows": [
      {
        "k": 0,
        "x": "0",
        "g": "14571204194602",
        "B2": "220",
        "p1": 0.508882319193,
        "pnest": 0.497347967712
      },
      {
        "k": 2,
        "x": "11362291495738",
        "g": "3208912698864",
        "B2": "444",
        "p1": 0.977333951198,
        "pnest": 0.977333951198
      }
    ]
  },
  {
    "name": "O121h3.5",
    "N": 121,
    "B": "220",
    "delta": "17010254256853",
    "rows": [
      {
        "k": 0,
        "x": "0",
        "g": "17010254256853",
        "B2": "220",
        "p1": 0.431924099256,
        "pnest": 0.409958024517
      },
      {
        "k": 2,
        "x": "12132745950422",
        "g": "4877508306431",
        "B2": "444",
        "p1": 0.949143669509,
        "pnest": 0.949143669509
      }
    ]
  },
  {
    "name": "O64h3",
    "N": 64,
    "B": "112",
    "delta": "10492375512896",
    "rows": [
      {
        "k": 0,
        "x": "0",
        "g": "10492375512896",
        "B2": "112",
        "p1": 0.504300185913,
        "pnest": 0.497825308212
      },
      {
        "k": 2,
        "x": "8770329614270",
        "g": "1722045898626",
        "B2": "228",
        "p1": 0.98716066763,
        "pnest": 0.98716066763
      }
    ]
  },
  {
    "name": "O144h2.5",
    "N": 144,
    "B": "264",
    "delta": "31188279325350",
    "rows": [
      {
        "k": 0,
        "x": "0",
        "g": "31188279325350",
        "B2": "264",
        "p1": 0.213469821664,
        "pnest": 0.141764810979
      },
      {
        "k": 2,
        "x": "15278820596100",
        "g": "15909458729250",
        "B2": "532",
        "p1": 0.677611297393,
        "pnest": 0.664097669048
      },
      {
        "k": 4,
        "x": "25943124003968",
        "g": "5245155321382",
        "B2": "1352",
        "p1": 0.980056961275,
        "pnest": 0.980056961275
      }
    ]
  }
]
Coarse and intermediate:
{
  "coarse": [
    {
      "name": "O441h4 tile",
      "N": 441,
      "B": "840",
      "delta": "48433242689721",
      "rows": [
        {
          "k": 0,
          "x": "0",
          "g": "48433242689721",
          "p1": 0.263671774055,
          "pnest": 0.227331478391
        },
        {
          "k": 2,
          "x": "25257477676656",
          "g": "23175765013065",
          "p1": 0.862176011089,
          "pnest": 0.862176011089
        }
      ]
    },
    {
      "name": "O144h4",
      "N": 144,
      "B": "264",
      "delta": "17301773275613",
      "rows": [
        {
          "k": 0,
          "x": "0",
          "g": "17301773275613",
          "p1": 0.468624058549,
          "pnest": 0.45954121899
        },
        {
          "k": 2,
          "x": "12733200530682",
          "g": "4568572744931",
          "p1": 0.980618068166,
          "pnest": 0.980618068166
        }
      ]
    },
    {
      "name": "O121h4",
      "N": 121,
      "B": "220",
      "delta": "14571204194602",
      "rows": [
        {
          "k": 0,
          "x": "0",
          "g": "14571204194602",
          "p1": 0.508882319193,
          "pnest": 0.502996618178
        },
        {
          "k": 2,
          "x": "11362291495738",
          "g": "3208912698864",
          "p1": 0.988434062664,
          "pnest": 0.988434062664
        }
      ]
    },
    {
      "name": "O121h3.5",
      "N": 121,
      "B": "220",
      "delta": "17010254256853",
      "rows": [
        {
          "k": 0,
          "x": "0",
          "g": "17010254256853",
          "p1": 0.431924099256,
          "pnest": 0.420554742406
        },
        {
          "k": 2,
          "x": "12132745950422",
          "g": "4877508306431",
          "p1": 0.973677419554,
          "pnest": 0.973677419554
        }
      ]
    },
    {
      "name": "O64h3",
      "N": 64,
      "B": "112",
      "delta": "10492375512896",
      "rows": [
        {
          "k": 0,
          "x": "0",
          "g": "10492375512896",
          "p1": 0.504300185913,
          "pnest": 0.500984027177
        },
        {
          "k": 2,
          "x": "8770329614270",
          "g": "1722045898626",
          "p1": 0.993424236538,
          "pnest": 0.993424236538
        }
      ]
    },
    {
      "name": "O144h2.5",
      "N": 144,
      "B": "264",
      "delta": "31188279325350",
      "rows": [
        {
          "k": 0,
          "x": "0",
          "g": "31188279325350",
          "p1": 0.213469821664,
          "pnest": 0.172196362911
        },
        {
          "k": 2,
          "x": "15278820596100",
          "g": "15909458729250",
          "p1": 0.80665436252,
          "pnest": 0.80665436252
        }
      ]
    }
  ],
  "middle": [
    {
      "name": "O441h4 tile",
      "N": 441,
      "B": "840",
      "delta": "48433242689721",
      "rows": [
        {
          "k": 0,
          "x": "0",
          "g": "48433242689721",
          "B2": "840",
          "p1": 0.263671774055,
          "pnest": 0.198346534312
        },
        {
          "k": 2,
          "x": "25257477676656",
          "g": "23175765013065",
          "B2": "1704",
          "p1": 0.760335447241,
          "pnest": 0.752247884794
        },
        {
          "k": 4,
          "x": "41687944312090",
          "g": "6745298377631",
          "B2": "4232",
          "p1": 0.989363165329,
          "pnest": 0.989363165329
        }
      ]
    },
    {
      "name": "O144h4",
      "N": 144,
      "B": "264",
      "delta": "17301773275613",
      "rows": [
        {
          "k": 0,
          "x": "0",
          "g": "17301773275613",
          "B2": "264",
          "p1": 0.468624058549,
          "pnest": 0.451550337465
        },
        {
          "k": 2,
          "x": "12733200530682",
          "g": "4568572744931",
          "B2": "552",
          "p1": 0.963566272853,
          "pnest": 0.963566272853
        }
      ]
    },
    {
      "name": "O121h4",
      "N": 121,
      "B": "220",
      "delta": "14571204194602",
      "rows": [
        {
          "k": 0,
          "x": "0",
          "g": "14571204194602",
          "B2": "220",
          "p1": 0.508882319193,
          "pnest": 0.49783434433
        },
        {
          "k": 2,
          "x": "11362291495738",
          "g": "3208912698864",
          "B2": "464",
          "p1": 0.97828972545,
          "pnest": 0.97828972545
        }
      ]
    },
    {
      "name": "O121h3.5",
      "N": 121,
      "B": "220",
      "delta": "17010254256853",
      "rows": [
        {
          "k": 0,
          "x": "0",
          "g": "17010254256853",
          "B2": "220",
          "p1": 0.431924099256,
          "pnest": 0.41085866089
        },
        {
          "k": 2,
          "x": "12132745950422",
          "g": "4877508306431",
          "B2": "464",
          "p1": 0.951228842284,
          "pnest": 0.951228842284
        }
      ]
    },
    {
      "name": "O64h3",
      "N": 64,
      "B": "112",
      "delta": "10492375512896",
      "rows": [
        {
          "k": 0,
          "x": "0",
          "g": "10492375512896",
          "B2": "112",
          "p1": 0.504300185913,
          "pnest": 0.498341305765
        },
        {
          "k": 2,
          "x": "8770329614270",
          "g": "1722045898626",
          "B2": "248",
          "p1": 0.988183862876,
          "pnest": 0.988183862876
        }
      ]
    },
    {
      "name": "O144h2.5",
      "N": 144,
      "B": "264",
      "delta": "31188279325350",
      "rows": [
        {
          "k": 0,
          "x": "0",
          "g": "31188279325350",
          "B2": "264",
          "p1": 0.213469821664,
          "pnest": 0.143794522236
        },
        {
          "k": 2,
          "x": "15278820596100",
          "g": "15909458729250",
          "B2": "552",
          "p1": 0.685619851539,
          "pnest": 0.67360585733
        },
        {
          "k": 4,
          "x": "26277740745229",
          "g": "4910538580121",
          "B2": "1352",
          "p1": 0.982477178599,
          "pnest": 0.982477178599
        }
      ]
    }
  ]
}
Graph literal/pair:
{
  "literal": [
    {
      "L": 3,
      "N": 9,
      "B": 12,
      "cnt": 6144,
      "m": [
        0,
        0,
        1,
        2,
        4,
        5,
        7,
        8,
        10,
        12
      ],
      "same": [
        0,
        4,
        6,
        9,
        12,
        12,
        9,
        6,
        4,
        0
      ],
      "sums": [
        12,
        16,
        22,
        28,
        27,
        28,
        20,
        12
      ]
    },
    {
      "L": 4,
      "N": 16,
      "B": 24,
      "cnt": 1572864,
      "m": [
        0,
        0,
        1,
        2,
        4,
        5,
        7,
        8,
        10,
        12,
        13,
        15,
        17,
        18,
        20,
        22,
        24
      ],
      "same": [
        0,
        4,
        8,
        11,
        14,
        17,
        20,
        22,
        24,
        22,
        20,
        17,
        14,
        11,
        8,
        4,
        0
      ],
      "sums": [
        24,
        30,
        48,
        63,
        90,
        94,
        107,
        109,
        120,
        106,
        102,
        83,
        76,
        43,
        24
      ]
    }
  ],
  "rank2": [
    {
      "L": 8,
      "N": 64,
      "B": 112,
      "r2max": 228,
      "maS": [
        18,
        19
      ],
      "controls": 2016
    },
    {
      "L": 11,
      "N": 121,
      "B": 220,
      "r2max": 444,
      "maS": [
        24,
        25
      ],
      "controls": 7260
    },
    {
      "L": 12,
      "N": 144,
      "B": 264,
      "r2max": 532,
      "maS": [
        26,
        27
      ],
      "controls": 10296
    },
    {
      "L": 21,
      "N": 441,
      "B": 840,
      "r2max": 1684,
      "maS": [
        44,
        45
      ],
      "controls": 97020
    }
  ]
}
New tile exact aggregate:
{
  "Z": "1051684604497099165072622893143949976929077619317914605114208342334157424719570774318574738902923909928563915402974586912967987425629826792326418201080228965550367675781250",
  "G": "49474003270270252889361652166958180751677072786494937381121359544745662547101102739627446020134013049455126428165966664450348938980483136903443759222628553860032484765625000",
  "X": "50295823337513251419956685494730085861291473350404368915180098521244931427658457690024335396964148512740393919238685392819466130694057511883442797351746660703210090000000000",
  "H": "-211789793112837181592449723288744906886477518951902523593369612418401827128392091196591955560279011715872459639436809599489251456984290870785239578961504517426674444765625000",
  "U": "-1812433242689721",
  "holes": 49
}

## Independent standalone hosted replay
```javascript
function tileFrontier(L, hole=-1) {
const C=1<<L; let p=Array(C).fill(0n),g=p.slice(); p[0]=1n;
for(let j=0;j<L*L;j++){
 let next=Array(C).fill(0n), moment=next.slice(), x=j%L,y=(j-x)/L;
 for(let mask=0;mask<C;mask++) if(p[mask]){
  for(let v=0;v<2;v++){
   let mut=(mask&~(1<<x))|(v<<x),w=1n,a=0;
   for(let [nb,z] of [[x>0?j-1:-1,x?((mask>>(x-1))&1):0],[y>0?j-L:-1,(mask>>x)&1]]) if(nb>=0){
    let align=(z===v); a+=Number(align); w *= (j===hole||nb===hole)?72n:(align?81n:64n);
   }
   next[mut]+=p[mask]*w;
   moment[mut]+=(g[mask]+BigInt(a)*p[mask])*w;
  }
 }
 p=next;g=moment;
}
return [p.reduce((a,b)=>a+b,0n),g.reduce((a,b)=>a+b,0n)];
}
function tileLiteral(L,hole=-1){let Z=0n,G=0n;for(let mask=0;mask<(1<<(L*L));mask++){let w=1n,a=0;for(let j=0;j<L*L;j++){let x=j%L,y=(j-x)/L;for(let i of [x>0?j-1:-1,y>0?j-L:-1])if(i>=0){let eq=(((mask>>i)^(mask>>j))&1)===0; a+=+eq;w*=hole===i||hole===j?72n:eq?81n:64n;}}Z+=w;G+=BigInt(a)*w;}return [Z,G]}

function graph(L){let N=L*L,edges=[],adj=Array.from({length:N},()=>[]);for(let y=0;y<L;y++)for(let x=0;x<L;x++){let v=y*L+x;for(let w of [x+1<L?v+1:-1,y+1<L?v+L:-1])if(w>=0){edges.push([v,w]);adj[v].push(w);adj[w].push(v)}}return {N,edges,adj,B:edges.length}}
function mbar(r){let z=0;while(z*z<4*r)z++;return 2*r-z}
function maxRowBound(B,r,kind){let m=mbar(r),a=B*mbar(r+2),b=B*(m+1)+4*(4*r-2*m);if(kind==="coarse")return a;if(kind==="primary"&&r===2)return Math.min(a,b,2*B+4);return Math.min(a,b)}
function literalGrid(L){let {N,edges,adj,B}=graph(L),M=1<<N,e=edges.map(([i,j])=>(1<<i)|(1<<j)),internal=new Uint8Array(M),rank=new Uint8Array(M),same=new Uint8Array(M),mMax=Array(N+1).fill(0),sMax=mMax.slice(),sumMax=Array(N-1).fill(0),count=0;
for(let S=0;S<M;S++){if(S)rank[S]=rank[S>>>1]+(S&1);let r=rank[S],a=0,b=0;for(let t of e){let j=S&t;if(j===t)a++;else if(j!==0)b++;count++;}internal[S]=a;same[S]=b;mMax[r]=Math.max(mMax[r],a);sMax[r]=Math.max(sMax[r],b);if(a>mbar(r)||b>4*r)throw Error("shape");}
for(let S=0;S<M;S++){let r=rank[S],m=internal[S];if(r+2>N)continue;let sum=0;for(let t of e)if((t&S)===0)sum+=internal[t|S];let ds=2*m+same[S],cross=0;for(let i=0;i<N;i++)if(!(S>>i&1)){let a=adj[i].filter(j=>S>>j&1).length;cross+=a*(adj[i].length-a)}
if(sum!==(B-ds+m)*(m+1)+cross||sum>maxRowBound(B,r,"primary"))throw Error("row");sumMax[r]=Math.max(sumMax[r],sum);}
return {L,N,B,cnt:count,m:mMax,same:sMax,sums:sumMax}}
function rank2Grid(L){let {N,B,adj}=graph(L),best=-1,bestPair=[],controls=0;for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let m=Number(adj[i].includes(j)),d=adj[i].length+adj[j].length,a=new Map();for(let x of adj[i].concat(adj[j]))if(x!==i&&x!==j)a.set(x,(a.get(x)||0)+1);let c=0;for(let [x,v] of a)c+=v*(adj[x].length-v);let z=(B-d+m)*(m+1)+c;if(z>best){best=z;bestPair=[i,j]}controls++}
if(best!==2*B+4)throw Error("rank2");return {L,N,B,r2max:best,maS:bestPair,controls}}

function gcd(a,b){while(b){let t=a%b;a=b;b=t;}return a<0n?-a:a}
const S=10n**12n;
const cases=[["O441h4 tile",21,8,-1812433242689721n],["O144h4",12,8,-593301773275613n],["O121h4",11,8,-498571204194602n],["O121h3.5",11,7,-440510254256853n],["O64h3",8,6,-202492375512896n],["O144h2.5",12,5,-391188279325350n]];
function schur(X,k,h2,B,kind){
 if(X<=0n)return false;
 let n=X,d=1n;
 for(let r=2;r<=k;r+=2){let a=X+BigInt((h2-4)*r)*S,c=BigInt(maxRowBound(B,r-2,kind))*S*S;
  let n2=a*n-c*d,d2=n;if(n2<=0n)return false;
  let G=gcd(n2,d2);n=n2/G;d=d2/G;
 }return true;
}
function cuts(kind){let result=[];for(let [name,L,h2,U]of cases){let N=L*L,B=2*L*(L-1),delta=-BigInt(N*h2)*S/2n-U,rows=[];
for(let k=0;k+2<=N;k+=2){let X=0n;if(k){if(!schur(delta-1n,k,h2,B,kind))break;let a=0n,b=delta-1n;while(b-a>1n){let m=(a+b)/2n;if(schur(m,k,h2,B,kind))b=m;else a=m}X=b;if(!schur(X,k,h2,B,kind)||schur(X-1n,k,h2,B,kind))throw Error("gate");}
 let G=delta-X,C=BigInt(maxRowBound(B,k,kind))*S*S;rows.push({k,x:String(X),g:String(G),B2:String(C/(S*S)),n:C,d:C+G*G});
}
let pn=1n,pd=1n;for(let i=rows.length-1;i>=0;i--){let a=rows[i];pn*=a.n;pd*=a.d;a.p1=Number((a.n*S+a.d-1n)/a.d)/Number(S);a.pnest=Number((pn*S+pd-1n)/pd)/Number(S);delete a.n;delete a.d;if(kind==="coarse")delete a.B2;}
result.push({name,N,B:String(B),delta:String(delta),rows})}
return result}

for(let n=2;n<=3;n++)for(let j=-1;j<n*n;j++) {
 let a=tileFrontier(n,j),b=tileLiteral(n,j);
 if(a[0]!==b[0]||a[1]!==b[1])throw Error("literal transfer");
}
let [Z,G]=tileFrontier(7),holes=Array.from({length:49},(_,i)=>tileFrontier(7,i)[0]),X=holes.reduce((a,b)=>a+b,0n),H=84n*Z-2n*G-4n*X,U441=9n*H*10n**12n/Z;
if(U441!==-1812433242689721n||(-196n*Z-H)*1000n<=109n*49n*Z)throw Error("tile");
if(109n*20n*2048n-50n*20n*2048n-1439n*1000n-20n*20n*2048n<=0n||1875n*10n>=2131n*9n)throw Error("volume");
console.log(JSON.stringify({tile:{Z:String(Z),G:String(G),X:String(X),H:String(H),U:String(U441),holeValues:holes.map(String)},literal:[3,4].map(literalGrid),rank2:[8,11,12,21].map(rank2Grid),primary:cuts("primary"),coarse:cuts("coarse"),middle:cuts("middle")},null,2));
```