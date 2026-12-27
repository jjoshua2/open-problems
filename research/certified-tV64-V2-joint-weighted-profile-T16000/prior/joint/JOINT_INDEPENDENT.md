# Exact joint weighted overlap Gram verifier (FINAL PASS)
Author /root/synthesis_transfer, assigned by /root/sc14_even_independent. Source local lift witnesses indexed i0..24, all cut −6118912 and integer scale 262144=2^18, vectors r physical coefficients in unnormalized orbit basis. Use signed permutation wedge maps from explicit orbital inversion parity; PH c_i→(-1)^(x+y)c_i† produces sign (-1)^Σoccupied(i+x+y)=(-1)^Σoccupied y, complement mask. Expand every vector r=sg×representative coefficient, append signed x↔y partner for x=-1,y=1, PH complement for n5..7. No sqrt factors. All local witness dimensions/rep/sizes compared against independent BFS; complete local block coverage for rank5..8 weighted mixed chars. Existing owner separately proves other local ranks and Hamiltonian symmetry; this is only global overlap of exact corrections.

Union 20-bit mask has left C0 columns with local 16 bits low + tail fixed high4 t; right C1 columns with local 16 bits high + head fixed low4 t. On union rank n, include local vector if its rank=n-pop(t). Cone Gram all same-side t equal inner product, other t disjoint; cross exact overlap of 12 central bits m, left local mask right.t+(m<<4), right local mask m+(left.t<<12). Central popcount must be n-pop(tL)-pop(tR). No signs from shifting block because tensor wedge factor ordering consecutive sites, fixed head/tail; owner confirms embedding. Exact actual integer dots use split hi=floor(r/65536), lo=nonnegative rem, bounded chunk accumulation <2^51, safe Number integer sums, reassemble BigInt. Same-side nonorthogonality retained. Toy synthetic explicit literal union20 maps compared [{"n":7,"checks":324,"M":18,"same":13,"cross":81,"pass":true,"min":"49517527086635005081812992","den":"4951760157141521099596496896"},{"n":8,"checks":1156,"M":34,"same":23,"cross":289,"pass":true,"min":"49517504913325517199900672","den":"4951760157141521099596496896"},{"n":9,"checks":1444,"M":38,"same":23,"cross":361,"pass":true,"min":"49517486682754225604132864","den":"4951760157141521099596496896"},{"n":10,"checks":1296,"M":36,"same":20,"cross":324,"pass":true,"min":"49517516038850952120238080","den":"4951760157141521099596496896"}]; actual partial direct literal spot checks [{"n":7,"k":72,"checks":31,"cache":55},{"n":10,"k":192,"checks":31,"cache":59}]. Gram positivity via L=Cholesky((λ2^36 I−G)/2^36−.01 I), round factor at 2^28, split hi/lo with exact guarded dot chunks, exact rational residual strictly diagonally dominant. Numeric proposal not proof. λ≥0 from exact PSD yields C Cᵀ≤λ2^36 I by singular-value equivalence, correction sum divided2^36≤λ on full union rank. Nominal target λ289000, fallback290400 (optional stronger λ288800 proved for all ranks), optional stricter rank-specific λ candidate ceil(powerRayleigh+max(10,2res)) selected only if exact proof passes (power method not bound). All ranks n7–10 proof λ uniform max among per-rank passes. No claim outside target rank unless owner combines independent lower floors and PH.

Precomputed partial exact Gram for 24/25 witnesses while i12 heavy pending. Cached entries keyed by immutable local vector ID i,col,n,chars and tail t; recompute new interacting columns, exact prior entries reused; standalone verifier also replays all fresh with no cache. Full joint proof passes all ranks7..10 at λ288800. Provisional i12 q was used to compute exact Gram while local proof ran; final i12 local witness now passes and all vector/shape fields byte-identical, so the former conditional proof is final.


## FINAL exact results
All 25 local witnesses now p.pass true. Final i12 SHA 90773fde3282a60a4b123a2d8cfc1d335517614e, provisional d873599ccf9f47b1b45aa67732e1193ee6c80705; exact comparison fields [["i",true],["n",true],["chars",true],["cut",true],["scale",true],["rep",true],["sizes",true],["vec",true]], complete validation {"expected":25,"dims":{"5":4368,"6":8008,"7":11440,"8":12870}}. No q changes. All four exact joint PSD certificates computed before final local proof arrived have unchanged inputs, hence valid. Exact rank spectra and dimension coverage:
{
  "lambda": 288800,
  "states": 92,
  "out": [
    {
      "n": 7,
      "k": 87,
      "M": 174,
      "same": 579,
      "cross": 7569,
      "nonzero": 7374,
      "reused": 6343,
      "gramHash": "bc4fa0f3e6f409b3",
      "power": {
        "e": 187377.62297179576,
        "res": 0.3044130228900589
      },
      "attempts": [
        {
          "lambda": 288800,
          "pass": true,
          "min": "49104138757540187752890368",
          "negativeControl": null
        }
      ],
      "proof": {
        "n": 7,
        "lambda": 288800,
        "pass": true,
        "min": "49104138757540187752890368",
        "den": "4951760157141521099596496896",
        "mh": 2051655,
        "ml": 65530,
        "cap": 534,
        "rows": 174
      }
    },
    {
      "n": 8,
      "k": 188,
      "M": 376,
      "same": 1626,
      "cross": 35344,
      "nonzero": 34768,
      "reused": 22870,
      "gramHash": "c54e45c14e38eb69",
      "power": {
        "e": 256745.14589834784,
        "res": 45.23538776232991
      },
      "attempts": [
        {
          "lambda": 288800,
          "pass": true,
          "min": "48668193827895764399947776",
          "negativeControl": null
        }
      ],
      "proof": {
        "n": 8,
        "lambda": 288800,
        "pass": true,
        "min": "48668193827895764399947776",
        "den": "4951760157141521099596496896",
        "mh": 2051655,
        "ml": 65534,
        "cap": 534,
        "rows": 376
      }
    },
    {
      "n": 9,
      "k": 278,
      "M": 556,
      "same": 2775,
      "cross": 77284,
      "nonzero": 75698,
      "reused": 44884,
      "gramHash": "e96951a9b2bae087",
      "power": {
        "e": 276174.07817767735,
        "res": 63.43483554326332
      },
      "attempts": [
        {
          "lambda": 288800,
          "pass": true,
          "min": "48308660258039532382846976",
          "negativeControl": null
        }
      ],
      "proof": {
        "n": 9,
        "lambda": 288800,
        "pass": true,
        "min": "48308660258039532382846976",
        "den": "4951760157141521099596496896",
        "mh": 2051655,
        "ml": 65535,
        "cap": 534,
        "rows": 556
      }
    },
    {
      "n": 10,
      "k": 312,
      "M": 624,
      "same": 3264,
      "cross": 97344,
      "nonzero": 93256,
      "reused": 55768,
      "gramHash": "828448a9d5299289",
      "power": {
        "e": 287681.2859432801,
        "res": 126.51826295651047
      },
      "attempts": [
        {
          "lambda": 288800,
          "pass": true,
          "min": "48158009054999502322139136",
          "negativeControl": null
        }
      ],
      "proof": {
        "n": 10,
        "lambda": 288800,
        "pass": true,
        "min": "48158009054999502322139136",
        "den": "4951760157141521099596496896",
        "mh": 2031777,
        "ml": 65535,
        "cap": 545,
        "rows": 624
      }
    }
  ]
}
All four λ288800 pass with exact strict positive residual. Total 1730 Gram residual rows (174+376+556+624). Gram exact correction operator bound ≤288800, joint reserve300000−288800=11200 in coefficient ticks. Owner separately combines with inherited outside-rank floors and cover identity; this independent verifier proves the necessary joint correction bound, not global energy on its own. 
## Final immutable witness map
[
  {
    "i": 0,
    "sha": "17e48bd80f4bb2edd1f55ee14c7dbbca398cd81c",
    "n": 5,
    "chars": {
      "x": -1,
      "y": -1,
      "s": -1
    },
    "rank": 0,
    "localPass": true
  },
  {
    "i": 1,
    "sha": "f4009e3f1c60dabd1324f1fe0b8693c1c3750176",
    "n": 5,
    "chars": {
      "x": -1,
      "y": -1,
      "s": 1
    },
    "rank": 0,
    "localPass": true
  },
  {
    "i": 2,
    "sha": "b6c87e58df03bfb92d2c113261003b323179f0d7",
    "n": 5,
    "chars": {
      "x": -1,
      "y": 1
    },
    "rank": 1,
    "localPass": true
  },
  {
    "i": 3,
    "sha": "5dceaac72c72d8753185afbd91bf126c9f67cc67",
    "n": 5,
    "chars": {
      "x": 1,
      "y": 1,
      "s": -1
    },
    "rank": 1,
    "localPass": true
  },
  {
    "i": 4,
    "sha": "05269f2bf8faab4bb5f8610a24fdf918c1603405",
    "n": 5,
    "chars": {
      "x": 1,
      "y": 1,
      "s": 1
    },
    "rank": 0,
    "localPass": true
  },
  {
    "i": 5,
    "sha": "5e048462b17d06a52ebaee6ba17a19c4b3ed87e5",
    "n": 6,
    "chars": {
      "x": -1,
      "y": -1,
      "s": -1
    },
    "rank": 1,
    "localPass": true
  },
  {
    "i": 6,
    "sha": "6e037d3ad46a45b516822d04ffa086e73ad667fa",
    "n": 6,
    "chars": {
      "x": -1,
      "y": -1,
      "s": 1
    },
    "rank": 1,
    "localPass": true
  },
  {
    "i": 7,
    "sha": "2b7faa9902e086db0cce04c30d1ff08d5ab98098",
    "n": 6,
    "chars": {
      "x": -1,
      "y": 1
    },
    "rank": 4,
    "localPass": true
  },
  {
    "i": 8,
    "sha": "07ef486598a086e533c0f23c799eb5a459d767be",
    "n": 6,
    "chars": {
      "x": 1,
      "y": 1,
      "s": -1
    },
    "rank": 1,
    "localPass": true
  },
  {
    "i": 9,
    "sha": "57d83b6ded439d3213f76badce6571d76df1f53a",
    "n": 6,
    "chars": {
      "x": 1,
      "y": 1,
      "s": 1
    },
    "rank": 1,
    "localPass": true
  },
  {
    "i": 10,
    "sha": "a801fb0dee3a83d23795668925659b7f0411b0e9",
    "n": 7,
    "chars": {
      "x": -1,
      "y": -1,
      "s": -1
    },
    "rank": 3,
    "localPass": true
  },
  {
    "i": 11,
    "sha": "37b10d0c858683c73f5cbb1bb187518f5610dda4",
    "n": 7,
    "chars": {
      "x": -1,
      "y": -1,
      "s": 1
    },
    "rank": 3,
    "localPass": true
  },
  {
    "i": 12,
    "sha": "90773fde3282a60a4b123a2d8cfc1d335517614e",
    "n": 7,
    "chars": {
      "x": -1,
      "y": 1
    },
    "rank": 5,
    "localPass": true
  },
  {
    "i": 13,
    "sha": "c50fa56a481e57449cd6767b2eb9d9fd9bee1bc8",
    "n": 7,
    "chars": {
      "x": 1,
      "y": 1,
      "s": -1
    },
    "rank": 3,
    "localPass": true
  },
  {
    "i": 14,
    "sha": "7566639710499afa0dd60ff2be8bb32c2abe187d",
    "n": 7,
    "chars": {
      "x": 1,
      "y": 1,
      "s": 1
    },
    "rank": 2,
    "localPass": true
  },
  {
    "i": 15,
    "sha": "6d44433b98e94701f20ef31ff808e04394d1e7a6",
    "n": 8,
    "chars": {
      "x": -1,
      "y": -1,
      "s": -1,
      "p": -1
    },
    "rank": 3,
    "localPass": true
  },
  {
    "i": 16,
    "sha": "15eb53fa32ad10559a0784388f67cc5a878fecea",
    "n": 8,
    "chars": {
      "x": -1,
      "y": -1,
      "s": -1,
      "p": 1
    },
    "rank": 1,
    "localPass": true
  },
  {
    "i": 17,
    "sha": "0841807a35a853b7d4725dfae21f3822d0f29dd6",
    "n": 8,
    "chars": {
      "x": -1,
      "y": -1,
      "s": 1,
      "p": -1
    },
    "rank": 2,
    "localPass": true
  },
  {
    "i": 18,
    "sha": "1db3700f2b4c9db3f7fffd8ccaa4409d6cef9be2",
    "n": 8,
    "chars": {
      "x": -1,
      "y": -1,
      "s": 1,
      "p": 1
    },
    "rank": 0,
    "localPass": true
  },
  {
    "i": 19,
    "sha": "c8ef6287642db5ae1bab7312b40126418e2b3f2c",
    "n": 8,
    "chars": {
      "x": -1,
      "y": 1,
      "p": -1
    },
    "rank": 2,
    "localPass": true
  },
  {
    "i": 20,
    "sha": "355f672570ed147dbc90ac10b556aadde7e1b757",
    "n": 8,
    "chars": {
      "x": -1,
      "y": 1,
      "p": 1
    },
    "rank": 2,
    "localPass": true
  },
  {
    "i": 21,
    "sha": "7e168d748b6a365d499e1be968fd07f75bf2e52a",
    "n": 8,
    "chars": {
      "x": 1,
      "y": 1,
      "s": -1,
      "p": -1
    },
    "rank": 1,
    "localPass": true
  },
  {
    "i": 22,
    "sha": "da41194ccd32723f60c61244619088fdd9071e54",
    "n": 8,
    "chars": {
      "x": 1,
      "y": 1,
      "s": -1,
      "p": 1
    },
    "rank": 3,
    "localPass": true
  },
  {
    "i": 23,
    "sha": "dc4fc3a5fb0467b586f586bf3c1299f1ac9c6912",
    "n": 8,
    "chars": {
      "x": 1,
      "y": 1,
      "s": 1,
      "p": -1
    },
    "rank": 0,
    "localPass": true
  },
  {
    "i": 24,
    "sha": "78b084843cf3cd636dda41d420d4eec74f98f77f",
    "n": 8,
    "chars": {
      "x": 1,
      "y": 1,
      "s": 1,
      "p": 1
    },
    "rank": 2,
    "localPass": true
  }
]
## Frozen companion artifacts
- /agent_notes/tv64_V2_joint_overlap_independent_replay_20261227.js: strict complete all-25 fresh standalone replay (no cache required)
- /agent_notes/tv64_V2_joint_overlap_independent_rows_n{7,8,9,10}_20261227.json: exact residual diagonal and radius per rank
- /agent_notes/tv64_V2_joint_overlap_independent_columns_20261227.json: all 92 state norms, witness SHA map, final proof summaries and i12 equality receipt
- /agent_notes/tv64_V2_joint_overlap_independent_columns_n{7,8,9,10}_20261227.json: exact column mapping, hashes

Cached only immutable prior24 Gram entries while i12 pending; reuse counts explicit. Fresh complete replay recomputes all same/cross Gram entries. Numerical power estimates not proof, strict directed Gram residual suffices. No refs or index edits made.
