# Spin-reflection cone synthesis and exact polarized-sector gap transfer to five actual finite Holstein heldouts
Author proof, independent audit pending. Prior P12 validated strict matrix-cone theorem is the foundation; this is a transferable proof/synthesis, not a literature novelty claim (spin-reflection positivity and matrix Feynman–Kac are standard techniques). Predeclared heldout gate: universal spinless fully polarized N=4 sector floor from fixed local δ=.19, then quantitative S=2 gap≥.15 on actual P16/O16/P24/O24/O60 (not P12/O12), using independent registered O12 full oscillator U embedded exactly. Primary gate passes; optional δ=.195 exact passes, δ=.2 effective-tail witness nonwin. No lower bound change to physical balanced ground, no nominal record, no phase/TDL claim.

## Exact cone extension and actual scope
The prior rigorous U=0 strict matrix-cone proof in /agent_notes/p12_signed_coherent_spin_reflection_20261227.md applies on any connected finite graph with real identical spin hopping, fixed equal spin populations k (0<k<L), positive oscillator frequencies and nonzero local density couplings at every site. Boundary real sign (O/P/AP) does not affect matrix-conjugation positivity. Ground unique, spin S=0 independent of entrywise CAR signs. The fixed-time control proof uses generic diagonal density D=Σ2^i N_i distinct mask eigenvalues; site-dependent g_i≠0 permits every necessary coordinate control. Same harmonic integrability applies positive frequencies. No complex magnetic flux, no disconnected graph, no missing-coupling case claimed.

Attractive onsite U_i≤0 adds H_U W=Σ_i U_i N_i W N_i in identical mask coefficient matrix representation, N_i diagonal projectors. Let C=Σ_i(−U_i) N_i W N_i, bounded (finite electronic dimension), cone-preserving completely positive superoperator. H=H0−C. Norm-convergent bounded perturbation Dyson expansion for e^−t(H0−C) has positive scalar integration weights and products of e^−sH0 and C; each preserves PSD cone, and zero-insertion term e^−tH0 strictly positivity improving from prior theorem. Thus full attractive-U semigroup strictly cone-positive; same elementary uniqueness, PSD ground and paired-singlet trace overlap prove unique global S=0. No approximation, no static U_eff substitution, no weaker claim about sign of effective interaction. Generalizes to site-dependent nonpositive U_i only. Can also phrase attractive U term as PSD Schur multiplier exp(+t |U| Σ_i n_a(i)n_b(i)), entrywise positive definite Gram expansion.

Repulsive U>0 cannot be transferred by this argument: at fixed k identical masks a≠b, onsite exp(−tU Σ_i n_a(i)n_b(i)) multiplier restricted to a,b has diagonal d=e^−tUk, offdiag c=e^−tU|a∩b|>d, determinant d²−c²<0. Apply to PSD all-ones 2×2 matrix, yields non-PSD. This is exact counterexample to isolated onsite cone preservation, not a no-go theorem for actual repulsive Hubbard–Holstein singlet ground, not proof full semigroup fails. Dataset listing 43 actual HubbardHolstein instance IDs all bare U>0 (min .025, max8). Explicit actual 504 AP half-filled U1, ω5,g4, source SHA5cf4cd1aa15d7e38030db8dc5e414417ed8ba16b, 252+252; static U_eff=1−2*16/5=−27/5 negative but bare U positive, cannot apply attraction theorem. All 43 excluded from this scope; no invented attractive-U benchmark or count inflation. Actual Holstein balanced spinful P4 and O12/P12 already independently handled, newly apply to five heldouts below.

## Actual source audit and variational embedding
All five official pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16 and live bytes identical, source files data/Holstein/chain_{N}_{b}_e4_w1_g1.json, params spinful2+2,U=0,t=ω=g=1,4 total, unshifted density/no zero point; finite O/P as indicated:
[
  {
    "N": 16,
    "b": "P",
    "sha": "8a861a8f3092a487da99f16683114de14cd39429",
    "params": {
      "t": 1,
      "w": 1,
      "g": 1,
      "spinless": false,
      "N_up": 2,
      "N_dn": 2
    },
    "rows": [
      [
        -10.81,
        "ED",
        null,
        "variational"
      ]
    ],
    "pin": "8a861a8f3092a487da99f16683114de14cd39429",
    "same": true
  },
  {
    "N": 16,
    "b": "O",
    "sha": "543dfe6a073169ea8be5eb1a33f7ce38c38a0c22",
    "params": {
      "t": 1,
      "w": 1,
      "g": 1,
      "spinless": false,
      "N_up": 2,
      "N_dn": 2
    },
    "rows": [
      [
        -10.797,
        "DMRG",
        null,
        "variational"
      ]
    ],
    "pin": "543dfe6a073169ea8be5eb1a33f7ce38c38a0c22",
    "same": true
  },
  {
    "N": 24,
    "b": "P",
    "sha": "be91a780bb18fd140a4632e87efeb332b872c57e",
    "params": {
      "t": 1,
      "w": 1,
      "g": 1,
      "spinless": false,
      "N_up": 2,
      "N_dn": 2
    },
    "rows": [
      [
        -10.83,
        "ED",
        null,
        "variational"
      ]
    ],
    "pin": "be91a780bb18fd140a4632e87efeb332b872c57e",
    "same": true
  },
  {
    "N": 24,
    "b": "O",
    "sha": "e0a95a29bea2fe513d5794ce95bbe96527ce4b23",
    "params": {
      "t": 1,
      "w": 1,
      "g": 1,
      "spinless": false,
      "N_up": 2,
      "N_dn": 2
    },
    "rows": [
      [
        -10.828,
        "DMRG",
        null,
        "variational"
      ]
    ],
    "pin": "e0a95a29bea2fe513d5794ce95bbe96527ce4b23",
    "same": true
  },
  {
    "N": 60,
    "b": "O",
    "sha": "b7d9c07accedecb167efbbdb7db04c095251f6e1",
    "params": {
      "t": 1,
      "w": 1,
      "g": 1,
      "spinless": false,
      "N_up": 2,
      "N_dn": 2
    },
    "rows": [
      [
        -10.846,
        "DMRG",
        null,
        "variational"
      ]
    ],
    "pin": "b7d9c07accedecb167efbbdb7db04c095251f6e1",
    "same": true
  }
]
Each graph connected and real, theorem unique singlet. Existing L−12 total for each, no dedicated U in checked upper register. Independently validated registered O12 mixed coherent-displaced rank2 exact upper −10.688450489320 total (proof research/certified-Holstein-O12-displaced-rank2-residual-refinement/independent/README.md). Embed this exact normalized open12 trial into contiguous sites0..11 of each larger actual chain, electron vacuum and oscillator vacuum on all remaining sites. Extra sites have zero density and zero phonon number, all added bonds either both exterior (zero) or one exterior (hop changes exterior electron occupation, trial bra orthogonal), including periodic closing bond. Original 11 open interior bonds unchanged. Thus exact Rayleigh equal, retaining full oscillator coherent support on embedded block and exterior vacuum. U=−10.688450489320 for all five, first dedicated exact U via existing validated witness, not new nominal record (nominal ED/DMRG stronger); full intervals [−12,U], width1.311549510680 total. No claim of new optimal state, transfer intentionally same witness with no optimization. Embedding spin S unchanged, but uniqueness theorem independent.

## Uniform full-oscillator S=2 floor for degree≤2 graphs
For fully polarized spinless N=4 sector (M_z=2), n_i∈{0,1}, t=ω=g=1, complete square H=−N+T+Σ shifted oscillator N_{x,i}. Work in literal spinless configuration basis x; one allowed electronic hop per edge x↔y changes two touched site occupations from (1,0) to(0,1), actual real fermion sign s=±1, T_xy=−s. Define A_e=[[1,−s],[-s,1]] on x,y; T=−diag(deg_x)+Σ_e A_e. Degree≤2 physical means each x/site participates in ≤2 allowed electronic hops; assign b=1/2 of shifted oscillator number at both touched sites in each endpoint configuration to that electronic edge. Exact capacity ≤1 per site, remaining oscillator positive; no double spending. This also covers periodic seam signs via sign on A_e; a diagonal sign flip at y transforms A_e to standard γ(1−σx), γ=1, with oscillator terms unchanged. Common/relative orthogonal rotation and common Weyl shift: common displacement identical (sum occupations1), discard common nonnegative number. Relative shifted centers ±1/√2 give full two-level oscillator
K=b(N+1/2)+1−σx + (b/√2)(a+a†)σz, b=1/2.
Parity σx(−1)^N=p=±1 reduces to scalar Jacobi diagonals b(n+1/2)+1−p(−1)^n and offdiag magnitude b√((n+1)/2), squared (n+1)/8. Include both parities. For tail ranks n≥M+1=9, sqrt(j/2)≤j/4 (j≥8), row dominance lower b(n+.5)−b(2n+1)/4≥bn/2; omitted backward boundary improves. Thus tail floor b(M+1)/2=9/4. For K−δ, tail inverse norm ≤1/(9/4−δ), scalar boundary Schur subtraction at M of (M+1)/(8*(9/4−δ)). Backward exact rational pivots d_n= b(n+.5)+1−p(−1)^n−δ−(n+1)/(8*d_{n+1}), for n=M..0 with d_{M+1}=9/4−δ. Strict all positive implies full half-line K≥δ, not truncated lower. Finite oscillator support form core; shifted oscillators/rotations preserve form domain; finite electronic sum and positive remainders justify full inequality.
Exact receipts both parities, M8:
[
  {
    "delta": [
      "19",
      "100"
    ],
    "out": [
      {
        "p": -1,
        "tail": [
          "103",
          "50"
        ],
        "min": [
          "49454206985646705664",
          "105080057689818833775"
        ],
        "pass": true,
        "rows": [
          {
            "n": 8,
            "num": "56793",
            "den": "10300",
            "approx": 5.513883495145631
          },
          {
            "n": 7,
            "num": "4797077",
            "den": "1419825",
            "approx": 3.3786396210800627
          },
          {
            "n": 6,
            "num": "4606172549",
            "den": "959415400",
            "approx": 4.801020026361886
          },
          {
            "n": 5,
            "num": "276806004386",
            "den": "115154313725",
            "approx": 2.4037831969286048
          },
          {
            "n": 4,
            "num": "210372186345807",
            "den": "55361200877200",
            "approx": 3.799993190401454
          },
          {
            "n": 3,
            "num": "7512500256521473",
            "den": "5259304658645175",
            "approx": 1.4284208168417332
          },
          {
            "n": 2,
            "num": "4203202307592753351",
            "den": "1502500051304294600",
            "approx": 2.797472322176645
          },
          {
            "n": 1,
            "num": "49454206985646705664",
            "den": "105080057689818833775",
            "approx": 0.47063361091434097
          },
          {
            "n": 0,
            "num": "17748131835840971889193",
            "den": "9890841397129341132800",
            "approx": 1.7944006099412415
          }
        ]
      },
      {
        "p": 1,
        "tail": [
          "103",
          "50"
        ],
        "min": [
          "113192580439661768593",
          "20383226110573989382800"
        ],
        "pass": true,
        "rows": [
          {
            "n": 8,
            "num": "36193",
            "den": "10300",
            "approx": 3.513883495145631
          },
          {
            "n": 7,
            "num": "4773327",
            "den": "904825",
            "approx": 5.275414582930401
          },
          {
            "n": 6,
            "num": "2762931749",
            "den": "954665400",
            "approx": 2.894136258630511
          },
          {
            "n": 5,
            "num": "297074243136",
            "den": "69073293725",
            "approx": 4.300855325051318
          },
          {
            "n": 4,
            "num": "113760426456407",
            "den": "59414848627200",
            "approx": 1.914680068785494
          },
          {
            "n": 3,
            "num": "9381992346780223",
            "den": "2844010661410175",
            "approx": 3.2988597666255774
          },
          {
            "n": 2,
            "num": "1775681577911644151",
            "den": "1876398469356044600",
            "approx": 0.9463243585575056
          },
          {
            "n": 1,
            "num": "101916130552869946914",
            "den": "44392039447791103775",
            "approx": 2.2958199672878776
          },
          {
            "n": 0,
            "num": "113192580439661768593",
            "den": "20383226110573989382800",
            "approx": 0.0055532220378471915
          }
        ]
      }
    ]
  },
  {
    "delta": [
      "39",
      "200"
    ],
    "out": [
      {
        "p": -1,
        "tail": [
          "411",
          "200"
        ],
        "min": [
          "525923619305437724407097",
          "1129942349409396266625400"
        ],
        "pass": true,
        "rows": [
          {
            "n": 8,
            "num": "150907",
            "den": "27400",
            "approx": 5.507554744525548
          },
          {
            "n": 7,
            "num": "101814877",
            "den": "30181400",
            "approx": 3.3734312192277365
          },
          {
            "n": 6,
            "num": "97653095647",
            "den": "20362975400",
            "approx": 4.79562017479037
          },
          {
            "n": 5,
            "num": "46846285565617",
            "den": "19530619129400",
            "approx": 2.3986072973538226
          },
          {
            "n": 4,
            "num": "35551010202540387",
            "den": "9369257113123400",
            "approx": 3.7944321276811306
          },
          {
            "n": 3,
            "num": "10119438461677720357",
            "den": "7110202040508077400",
            "approx": 1.4232279763676885
          },
          {
            "n": 2,
            "num": "5649711747046981333127",
            "den": "2023887692335544071400",
            "approx": 2.791514454306146
          },
          {
            "n": 1,
            "num": "525923619305437724407097",
            "den": "1129942349409396266625400",
            "approx": 0.4654428781966886
          },
          {
            "n": 0,
            "num": "187906048799299998065681867",
            "den": "105184723861087544881419400",
            "approx": 1.7864385806389393
          }
        ]
      },
      {
        "p": 1,
        "tail": [
          "411",
          "200"
        ],
        "min": [
          "87111607090509947163067",
          "217989193383490692705419400"
        ],
        "pass": true,
        "rows": [
          {
            "n": 8,
            "num": "96107",
            "den": "27400",
            "approx": 3.5075547445255473
          },
          {
            "n": 7,
            "num": "101294877",
            "den": "19221400",
            "approx": 5.26990109981583
          },
          {
            "n": 6,
            "num": "58527424847",
            "den": "20258975400",
            "approx": 2.888962728440847
          },
          {
            "n": 5,
            "num": "50279637725617",
            "den": "11705484969400",
            "approx": 4.295391250943978
          },
          {
            "n": 4,
            "num": "19201745484053587",
            "den": "10055927545123400",
            "approx": 1.9094952104508183
          },
          {
            "n": 3,
            "num": "12646848284649760357",
            "den": "3840349096810717400",
            "approx": 3.2931506917307463
          },
          {
            "n": 2,
            "num": "2380458805800295630327",
            "den": "2529369656929952071400",
            "approx": 0.9411272880886858
          },
          {
            "n": 1,
            "num": "1089945966917453463527097",
            "den": "476091761160059126065400",
            "approx": 2.2893611186668283
          },
          {
            "n": 0,
            "num": "87111607090509947163067",
            "den": "217989193383490692705419400",
            "approx": 0.00039961433747434243
          }
        ]
      }
    ]
  },
  {
    "delta": [
      "1",
      "5"
    ],
    "out": [
      {
        "p": -1,
        "tail": [
          "41",
          "20"
        ],
        "min": [
          "170655122963829",
          "370786996706780"
        ],
        "pass": true,
        "rows": [
          {
            "n": 8,
            "num": "4511",
            "den": "820",
            "approx": 5.501219512195122
          },
          {
            "n": 7,
            "num": "303881",
            "den": "90220",
            "approx": 3.368222123697628
          },
          {
            "n": 6,
            "num": "29113131",
            "den": "6077620",
            "approx": 4.790219033108355
          },
          {
            "n": 5,
            "num": "464535127",
            "den": "194087540",
            "approx": 2.3934309590404412
          },
          {
            "n": 4,
            "num": "35201251037",
            "den": "9290702540",
            "approx": 3.7888685904478434
          },
          {
            "n": 3,
            "num": "998331756747",
            "den": "704025020740",
            "approx": 1.4180344836290826
          },
          {
            "n": 2,
            "num": "18539349835339",
            "den": "6655545044980",
            "approx": 2.7855494493756687
          },
          {
            "n": 1,
            "num": "170655122963829",
            "den": "370786996706780",
            "approx": 0.46025109963277333
          },
          {
            "n": 0,
            "num": "6069892549750039",
            "den": "3413102459276580",
            "approx": 1.778409122542596
          }
        ]
      },
      {
        "p": 1,
        "tail": [
          "41",
          "20"
        ],
        "min": [
          "-14498100528309",
          "3048857563224820"
        ],
        "pass": false,
        "rows": [
          {
            "n": 8,
            "num": "2871",
            "den": "820",
            "approx": 3.5012195121951217
          },
          {
            "n": 7,
            "num": "302281",
            "den": "57420",
            "approx": 5.264385231626611
          },
          {
            "n": 6,
            "num": "2490613",
            "den": "863660",
            "approx": 2.8837887594655305
          },
          {
            "n": 5,
            "num": "213690883",
            "den": "49812260",
            "approx": 4.289925472162877
          },
          {
            "n": 4,
            "num": "8138672953",
            "den": "4273817660",
            "approx": 1.9043098233161402
          },
          {
            "n": 3,
            "num": "535107603063",
            "den": "162773459060",
            "approx": 3.287437682735204
          },
          {
            "n": 2,
            "num": "3338819573791",
            "den": "3567384020420",
            "approx": 0.9359293966333093
          },
          {
            "n": 1,
            "num": "152442878161241",
            "den": "66776391475820",
            "approx": 2.2828858342314167
          },
          {
            "n": 0,
            "num": "-14498100528309",
            "den": "3048857563224820",
            "approx": -0.004755256756886391
          }
        ]
      }
    ]
  }
]
δ=.19 predeclared primary passes; δ=.195=39/200 optional exact passes; δ=.2 fails p=+ tail comparison pivot (not actual relative ground or all-method no-go).
Sum edge bounds δ I_e contributes δ deg_x, so H≥−N−(1−δ)deg_x≥−N−2N(1−δ)=−3N+2Nδ. For N=4 δ=.195 gives exact E(S2)≥−12+8*.195=−10.44 total (all actual five heldouts, irrespective signed P seam). Ground U≤−10.688450489320 yields strict E(S2)−E0≥.248450489320 total; primary δ=.19 yields weaker .208450489320, both robust >.15 gate. This is fully polarized maximal-spin excitation separation, not first gap or quantitative S1; unique S0 separately cone theorem and qualitative gap by compact resolvent. Existing completed-square S2 floor weaker in dilute large chains; O12 stronger S2 floor−10.345946675964 retained, no replacement. P12 prior S2 floor−10.464101615138 can optionally improve to−10.44 (difference .024101615138), gap against latest U−10.746283623394 ≥.306283623394 if that U independently audited; not needed for heldout gate. No S1 lower improvement, no claim of phase or thermodynamic-limit spin gap.

## Independent replay
Rational recurrence can be rebuilt in any exact fraction library; numerator/denominator receipts included for all9 pivots and both parity, positive tail. Audit literal physical capacity by noting each occupied-to-empty hop touches site degree≤2 at fixed configuration and signed A_e local flip. Verify source files pin/live, registry O12 independent U and embedding edges. Attractive-U proof audit separately as bounded Dyson positive cone expansion; repulsive multiplier counterexample explicit. No shared registry or public edits.
