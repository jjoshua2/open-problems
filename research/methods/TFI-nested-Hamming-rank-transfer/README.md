# Cross-family transfer: nested Hamming-rank eigen-row cuts for actual transverse-field Ising
Author exact hosted-JS calculations. **Independent agent review is pending**; this packet has two separately written exact contraction algorithms and exhaustive small-mask controls, not an independent external audit. No VM/GPU or registry changes. Preregistered before calculation to root: transfer HEG rank-two row and J1J2 Hamming-tail ideas to TFI X-rank; primary O441 h4 (new exact tiled trial), held-out O121/O144 h4, O64 h3; extra O121 h3.5 and O144 h2.5 exploratory transfers, clearly separated. Material target rank-zero cap improvement ≥10% or new strict low Hamming tail.

## Source and existing witnesses
Actual Pauli H=-sum_{NN} Z_i Z_j-h sum_i X_i; open simple square, no constant. Official repo quantum-many-body-leaderboard/quantum-many-body-leaderboard data/TFIsing/<id>.json and fork jjoshua2/quantum-many-body-leaderboard identical fresh blob hashes listed in SOURCE JSON below (12 reads). Geometry L×L open, N=L², B=2L(L−1), degree≤4. Existing independent U total (outward):
- O144 h4 −593.301773275613 and O144 h2.5 −391.188279325350, from research/certified-TFI-O144-width13-entropy-witness/independent/INDEPENDENT_AUDIT.md and current CERTIFIED_FINITE_VARIATIONAL_UPPERS.md blob (fetch current before registration).
- O121 h4 −498.571204194602 and h3.5 −440.510254256853, from research/certified-TFI-O121-bulk-k4-checkpointed-frontier-upper/{h4,h3.5}/independent/README.md and same register.
- O64 h3 −202.492375512896, from research/certified-TFI-O64-D2-width19-horizontal-range4-directed-upper/independent/INDEPENDENT_AUDIT.md and same register.
- O441 h4 new tiled exact witness below; no stronger dedicated U found in register. Nominal PEPS −1819.98054 substantially lower, no record or MC uncertainty/ground equality. All source nominal energies excluded from proof.

## General nested cut
For normalized ground ψ (or any eigenvector with E≤U), orthogonal projections P_k onto ranks r≤k (count defined below), assume H changes rank by at most two and parity even so that P_kH(1−P_k) couples only rank k to k+2. If P_k H P_k ≥ L_k P_k and g_k=L_k−U>0, restricted eigen-row gives (P_kHP_k−E)P_kψ=−P_kH P_{r=k+2}ψ. Hence g_k² p_k≤ b_k² (p_{k+2}−p_k), where p_k=||P_kψ||² and b_k² rigorous upper on squared norm of off-diagonal coupler. This remains valid p_k=0, b=0 or any ground mixture by linearity. Thus p_k≤q_k p_{k+2}, q_k=b_k²/(g_k²+b_k²) in [0,1). Multiply consecutive ratios **only because the same state and nested probabilities satisfy them all**, not independence: p_k≤prod_{j=k,k+2,…,K} q_j. Strict positive gap required at every used cut; no assertion when next gate fails. For unbounded continuum operators need independently establish operator domains and bounded finite-to-complement coupling (not automatically true e.g. HEG full-rank continuum cuts). This transfers HEG one-row depletion, J1J2 Hamming cut and phonon rank-block Schur algebra, not a new global energy or gap theorem.

## Actual TFI X basis and compressed ranks
In standard Z basis h>0 connects every configuration by negative off-diagonal single flips; unique strictly positive ground by irreducible Perron-Frobenius. Global spin flip G=prod X_i commutes and permutes positive components ⇒ actual ground even, G=+1. In X basis each state labeled occupied subset S of minus-X spins, rank r=|S|, G=(−1)^r. Diagonal E_d=−hN+2hr; each literal NN Z_i Z_j flips its two endpoints, changing r by −2,0,+2, distinct e give distinct output. Same-rank absolute row sum c(S) ≤4r. Hence H_rr ≥ (−hN+(2h−4)r)I. For rank cross r→r+2, K_r adjacency from S to S∪e for e disjoint S (entries −1, sign irrelevant); row/col absolute degree bound gives ||K_r||²≤B mbar(r+2), with mbar(r)=2r−ceil(2 sqrt(r)) including r=0. This square isoperimetric bound follows horizontal internal edges ≤r−R (R nonempty rows), vertical ≤r−C, RC≥r, R+C≥ceil(2 sqrt(r)). Compute ceil integer by smallest q with q²≥4r. No periodic transfer.

Improved exact row-count identity: matrix K_r K_r^T nonnegative (signs cancel). Row sum for S size r equals sum_{e disjoint S} m(S∪e). Let m=m(S) internal edge count, d_S=sum degrees of sites in S, a_x=# neighbors of outside site x in S. Exact row sum
  (B−d_S+m)(m+1)+sum_{x outside S} a_x(deg(x)−a_x).
The first factor counts add-edges outside S, second counts base m+1; the remaining term counts cross links S→e endpoints. Upper ≤ B(m+1)+4(4r−2m), since deg≤4, d_S≤4r. B≥8 actual so maximized at mbar(r). Thus b_r²≤min(B mbar(r+2), B(mbar(r)+1)+4(4r−2mbar(r))). Rank0 exact B. Rank2 sharper b_2²≤2B+4: if two sites adjacent m=1, no common neighbors (square triangle-free), second term ≤3(d_S−2), row≤2B+d_S−4≤2B+4; if nonadjacent m=0, second term≤3d_S, row≤B+2d_S≤B+16≤2B+4 for B≥12. For all four actual sizes, exhaustive literal pair evaluation gives max exactly 2B+4 (does not mean actual operator norm exact). All literal 3×3/4×4 masks and edge transitions checked against both old and improved general formulas, results below. Rank2 control m≤1.

For each k even, quadratic form on ranks 0,2,…,k: norm-vector y_r=||ψ_r||, lower by tridiagonal real symmetric with diagonal (2h−4)r−hN and offdiagonal −sqrt(b_{r−2}²). To certify L_k=−hN−x_k, x positive, apply Sylvester exact scaled determinant recurrence with S=10^12, integer X=x*S. D_0=1,D_1=X,D_{j+1}=(X+(2h−4)r*S)D_j−b_{r−2}²*S² D_{j−1} for r=2j. Every leading principal determinant positive ⇒ strict tridiag SPD after shift. No square roots evaluated. For k=0 use exact x=0. Binary search smallest integer X with positive pivots at fixed k and X<δ*S, δ=−hN−U. Confirm X−1 fails (only scalar tridiagonal witness; no physical impossibility) and X passes. If minimum positive X unavailable below δ*S, stop future cuts (nested inclusion, no improved L inference). For each accepted cut g*S=δ*S−X, exact q_n=b²*S² and q_d=q_n+g_scaled². Compute every nested product exact integers, divide with upward ceiling at 10^-12. Exact row results and intermediate weaker controls below.

## Exact tiled O441 trial and total energy
On 7×7 open tile, positive Z-basis amplitudes ψ(s)=9^{# aligned NN}8^{# antialigned NN}, fixed a priori h4 ratio 9/8, no optimized fit. Norm Z, aligned weighted moment G=sum_s A(s) ψ(s)^2, ordered X matrix element X=sum_{i,s}ψ(s)ψ(s^i). Energy numerator H=B_tile Z−2G−4X; B_tile=84. Under flipping all tile spins ψ unchanged ⇒ each ⟨Z_i⟩=0. 21×21 = 3×3 tiles, all intertile Z Z contributions exactly zero, trial energy U=9H/Z rounded up to −1812.433242689721. Pauli total. Per-site > nominal stronger −1819.98054 total, no record. Exact tile arithmetic BigInt author DP over 128 column states and edge-by-edge integer weights. For each X hole, incident edge product is 9×8, other edges squared. D4 orbits of hole sites cover49, nine? actually ten representatives (see JSON), sum multiplicities49. Exact independently written second algorithm sums all49 holes (no D4), computes G as twice vertical weighted alignment via square rotation, uses integer alignment counts and precomputed powers instead of edge products. Z,2Gvertical,X match exactly. Full frozen output below. Second calculation executed directly in hosted JS, not another agent; request independent replay before registry.

## Main outputs and controls
O441 h4 zero-rank p≤.197673716595 vs one-row .263671774055 (~25% smaller); radius2≤.749696160325, radius4≤.988813657818. O144 h2.5 exploratory zero-rank .141764810979 vs .213469821664 (~33.6%), radius2≤.664097669048, radius4≤.980056961275. Four others all new strict radius2; 10% zero-rank gate fails, preserve as nonwins in that comparison. No uniform improvement over other observable-specific inequalities, no actual wavefunction overlap value; all caps conservative. Existing O144 mean-X secant proof different observable and remains stronger where applicable. No inference of absence of paramagnetic phase: even paramagnetic correlated ground is not bare product. No first excitation gap, thermal state, or new physical phase.

## Volume-compatible extension (author exact, please independently audit)
Same tile witness for open squares L multiple7, h=4. Unpaired boundary absent; all intertile contributions vanish. Exact integer test (-196*Z−H)*1000 >109*49*Z gives δ≥.109N for the all-volume upper (strict). Take positive weights on a retained basis state w(S)=t^{r/2}, t=1/40. Diagonal similarity Gershgorin in the rank≤k even cut: negative row magnitude from same c, down m, up B−c−m gives c+m/t+(B−c−m)t; boundary removal only reduces this. Since c+2m=d_S≤4r and (1/t−t)/2 ≥1−t, row lower ≥−4N−B t+[8−2(1/t−t)]r ≥−4N−N/20−(1439/20)k. For even k≤N/2048, g≥(.109−.05−1439/(20·2048))N>.02N (integer test positive). Crude b_k²≤ B mbar(k+2)≤4N(k+2)≤3N²/1024 for N≥8192. Then q_k≤(3/1024)/(3/1024+1/2500)=1875/2131<9/10. With k0 largest even≤N/4096, K largest even≤N/2048, # cut factors = (K−k0)/2+1 ≥ floor(N/8192). Thus P(r≤N/4096)≤(9/10)^floor(N/8192) in every actual finite ground of this compatible open-square sequence (L multiple7), N≥8192; consequent liminf mean r/N≥1/4096, limsup mean X≤1−1/2048. No TDL phase classification, no assertion for arbitrary boundary selections, no finite-T claim. This is an elementary new lower-tail proof not a wavefunction reconstruction, no claim literature novelty. A direct stronger mean-X bound may coexist, nested proof controls a distribution event.

## Exact frozen receipts
SOURCES:
[
  {
    "repo": "quantum-many-body-leaderboard/quantum-many-body-leaderboard",
    "id": "square_441_O_4",
    "sha": "2bdf9cc66b49ffe74f2db9f97170eb1ba0ee3373",
    "sites": 441,
    "h": 4,
    "bound": "O",
    "model": "TFIsing",
    "nominal": [
      -1819.98054
    ]
  },
  {
    "repo": "quantum-many-body-leaderboard/quantum-many-body-leaderboard",
    "id": "square_144_O_4",
    "sha": "d89bed65ba94c10ec92ac820be2d2ab533ff59b3",
    "sites": 144,
    "h": 4,
    "bound": "O",
    "model": "TFIsing",
    "nominal": [
      -593.53892352
    ]
  },
  {
    "repo": "quantum-many-body-leaderboard/quantum-many-body-leaderboard",
    "id": "square_121_O_4",
    "sha": "b639c373edcddfd66c67e82d04a02e5f3413774a",
    "sites": 121,
    "h": 4,
    "bound": "O",
    "model": "TFIsing",
    "nominal": [
      -498.60591
    ]
  },
  {
    "repo": "quantum-many-body-leaderboard/quantum-many-body-leaderboard",
    "id": "square_121_O_3.5",
    "sha": "bb3dea3de1e1cd186aa0b25ae1fcc0061ee15191",
    "sites": 121,
    "h": 3.5,
    "bound": "O",
    "model": "TFIsing",
    "nominal": [
      -440.58036
    ]
  },
  {
    "repo": "quantum-many-body-leaderboard/quantum-many-body-leaderboard",
    "id": "square_64_O_3",
    "sha": "5127dd95ef41072cbc31c09ef174b7ed650f3f31",
    "sites": 64,
    "h": 3,
    "bound": "O",
    "model": "TFIsing",
    "nominal": [
      -202.5077
    ]
  },
  {
    "repo": "quantum-many-body-leaderboard/quantum-many-body-leaderboard",
    "id": "square_144_O_2.5",
    "sha": "617a216c6095610cd1fbedd1b90cf4b6ebc1aa86",
    "sites": 144,
    "h": 2.5,
    "bound": "O",
    "model": "TFIsing",
    "nominal": [
      -395.66232
    ]
  },
  {
    "repo": "jjoshua2/quantum-many-body-leaderboard",
    "id": "square_441_O_4",
    "sha": "2bdf9cc66b49ffe74f2db9f97170eb1ba0ee3373",
    "sites": 441,
    "h": 4,
    "bound": "O",
    "model": "TFIsing",
    "nominal": [
      -1819.98054
    ]
  },
  {
    "repo": "jjoshua2/quantum-many-body-leaderboard",
    "id": "square_144_O_4",
    "sha": "d89bed65ba94c10ec92ac820be2d2ab533ff59b3",
    "sites": 144,
    "h": 4,
    "bound": "O",
    "model": "TFIsing",
    "nominal": [
      -593.53892352
    ]
  },
  {
    "repo": "jjoshua2/quantum-many-body-leaderboard",
    "id": "square_121_O_4",
    "sha": "b639c373edcddfd66c67e82d04a02e5f3413774a",
    "sites": 121,
    "h": 4,
    "bound": "O",
    "model": "TFIsing",
    "nominal": [
      -498.60591
    ]
  },
  {
    "repo": "jjoshua2/quantum-many-body-leaderboard",
    "id": "square_121_O_3.5",
    "sha": "bb3dea3de1e1cd186aa0b25ae1fcc0061ee15191",
    "sites": 121,
    "h": 3.5,
    "bound": "O",
    "model": "TFIsing",
    "nominal": [
      -440.58036
    ]
  },
  {
    "repo": "jjoshua2/quantum-many-body-leaderboard",
    "id": "square_64_O_3",
    "sha": "5127dd95ef41072cbc31c09ef174b7ed650f3f31",
    "sites": 64,
    "h": 3,
    "bound": "O",
    "model": "TFIsing",
    "nominal": [
      -202.5077
    ]
  },
  {
    "repo": "jjoshua2/quantum-many-body-leaderboard",
    "id": "square_144_O_2.5",
    "sha": "617a216c6095610cd1fbedd1b90cf4b6ebc1aa86",
    "sites": 144,
    "h": 2.5,
    "bound": "O",
    "model": "TFIsing",
    "nominal": [
      -395.66232
    ]
  }
]
TILE:
{
  "L": 7,
  "h": 4,
  "A": "9",
  "B": "8",
  "z": "1051684604497099165072622893143949976929077619317914605114208342334157424719570774318574738902923909928563915402974586912967987425629826792326418201080228965550367675781250",
  "g": "49474003270270252889361652166958180751677072786494937381121359544745662547101102739627446020134013049455126428165966664450348938980483136903443759222628553860032484765625000",
  "xx": "50295823337513251419956685494730085861291473350404368915180098521244931427658457690024335396964148512740393919238685392819466130694057511883442797351746660703210090000000000",
  "en": "-211789793112837181592449723288744906886477518951902523593369612418401827128392091196591955560279011715872459639436809599489251456984290870785239578961504517426674444765625000",
  "holes": [
    {
      "id": 0,
      "m": 4,
      "z": "1037027156064442744767138590529248376517005728609429474896189948837885083616745370959503736388903784386559093280066397588866669105822252821640117360081516333772622500000000"
    },
    {
      "id": 1,
      "m": 8,
      "z": "1029675159022788300034999178211150763321333323615760593849462694687344523101326287514408410962563534771490200719419007920519158733656362073061373393602105541132500000000000"
    },
    {
      "id": 2,
      "m": 8,
      "z": "1029672331527789641510002955055717167578765249107758640678604326814170144925837125656785545972258386188451157113450992631930306021713203152068388251038178763807700000000000"
    },
    {
      "id": 3,
      "m": 4,
      "z": "1029672291077180716053200004279757421467040424880666208748536792109803751387167644669455553663135533971379274089145118194278350359723379241371164850287320590572500000000000"
    },
    {
      "id": 8,
      "m": 4,
      "z": "1022176694493877116678020491485359274951017910556373895906429157237836221203615393235547388724995442154172327273334799823240196254279001354499510480172265315652000000000000"
    },
    {
      "id": 9,
      "m": 8,
      "z": "1022171044868373294568445043556520613833881344316574804240490461940562392198190798476988465770862686768697494624010975319248030213488337234224147947965463141700000000000000"
    },
    {
      "id": 10,
      "m": 4,
      "z": "1022170962538714904222477771717154834411405125096708245345433393064142164526020110073562337371965398746766049840807790711766759188132050591955671436498726296900000000000000"
    },
    {
      "id": 16,
      "m": 4,
      "z": "1022165240083142533617167741066716158807953202312440302410023245606807521365640603567224581461747837592932815995723301794257803301667647780311279279473286962500000000000000"
    },
    {
      "id": 17,
      "m": 4,
      "z": "1022165152911545653661486466307940076977472505474804458541855626405504249891408722697179986939126545045245262665678553293747333772072091367690912420717518642500000000000000"
    },
    {
      "id": 24,
      "m": 1,
      "z": "1022165065486026855051143818598272930892054426361926261637766000660398977893232616028981677119173483323063807004613740221257723016408599578736897301978144562500000000000000"
    }
  ],
  "U441scaled": "-1812433242689721",
  "U441": -1812.433242689721,
  "delta": 48.433242689721
}
PRIMARY exact rows:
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
COARSE pre-improvement count control:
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
]
INTERMEDIATE count control:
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
LITERAL all masks:
[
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
]
R2 exact full-pair maxima actual:
[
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

## Replay code
```js

// Self-contained JS replay pseudocode in executable form. All arithmetic furnishing bounds BigInt.
const L=7,h=4,A=9n,B=8n,M=1<<L,pop=Array.from({length:M},(_,i)=>i.toString(2).replace(/0/g,"").length);
function calc(hole=-1,aligned=false){let dp=null,gd=null;for(let x=0;x<L;x++){let w=[],a=[];for(let s=0;s<M;s++){let t=1n,v=0;for(let y=0;y<L-1;y++){let eq=(((s>>y)^(s>>(y+1)))&1)===0;v+=+eq;let incident=hole===x*L+y||hole===x*L+y+1;t*=incident?A*B:(eq?A*A:B*B)}w[s]=t;a[s]=v;}
if(x===0){dp=w;gd=w.map((v,s)=>v*BigInt(a[s]));continue;}
let next=Array(M).fill(0n),ng=Array(M).fill(0n);
for(let s=0;s<M;s++){let sum=0n,gs=0n;for(let u=0;u<M;u++){let k=1n;for(let y=0;y<L;y++){let eq=(((s^u)>>y)&1)===0,inc=hole===x*L+y||hole===(x-1)*L+y;k*=inc?A*B:(eq?A*A:B*B)}sum+=k*dp[u];if(aligned)gs+=k*(gd[u]+BigInt(L-pop[s^u])*dp[u]);}
next[s]=sum*w[s];if(aligned)ng[s]=(gs+sum*BigInt(a[s]))*w[s];}
dp=next;gd=ng;}return [dp.reduce((a,b)=>a+b,0n),gd.reduce((a,b)=>a+b,0n)]}
let [z,g]=calc(-1,true), xx=0n;const seen=new Set(),holes=[];for(let x=0;x<L;x++)for(let y=0;y<L;y++){let id=x*L+y;if(seen.has(id))continue;let orbit=new Set();for(let sx of [x,L-1-x])for(let sy of [y,L-1-y]){orbit.add(sx*L+sy);orbit.add(sy*L+sx)}for(let o of orbit)seen.add(o);let [zj]=calc(id,false);xx+=BigInt(orbit.size)*zj;holes.push({id,m:orbit.size,z:zj.toString()})}
const H=84n*z-2n*g-4n*xx;const S=10n**12n;const tileU=9n*H*S/z;
if(tileU!==-1812433242689721n)throw Error("tile mismatch");if((-196n*z-H)*1000n<=109n*49n*z)throw Error("tiling deficit");
// Alternate contraction literal, all holes, G_vertical, independently formed powers and alignment counts.
function alt(){const K=1<<L,pc=i=>{let r=0;while(i){i&=i-1;r++}return r},sqs=Array.from({length:L+1},(_,n)=>A**BigInt(2*n)),sqt=Array.from({length:L+1},(_,n)=>B**BigInt(2*n));
function val(c,j,a){return sqs[a]*sqt[c-j-a]*(A*B)**BigInt(j)}
function contract(holeX=-1,holeY=-1){let p=null,gs=null;for(let x=0;x<L;x++){let q=Array(K).fill(0n),gg=Array(K).fill(0n);for(let s=0;s<K;s++){let v=L-1-pc((s^(s>>1))&((1<<(L-1))-1));let j=0,m=0;if(x===holeX){if(holeY>0){j++;m+=+((((s>>(holeY-1))^(s>>holeY))&1)===0)}if(holeY<L-1){j++;m+=+((((s>>holeY)^(s>>(holeY+1)))&1)===0)}}
let w=val(L-1,j,v-m);if(p===null){q[s]=w;gg[s]=BigInt(v)*w;continue;}let sum=0n,sg=0n;for(let t=0;t<K;t++){let adj=L-pc(s^t),inc=+(x===holeX||x-1===holeX);let a=inc?+((((s^t)>>holeY)&1)===0):0;let span=val(L,inc,adj-a);sum+=p[t]*span;sg+=gs[t]*span;}q[s]=sum*w;gg[s]=(sg+BigInt(v)*sum)*w;}p=q;gs=gg;}return [p.reduce((x,y)=>x+y,0n),gs.reduce((x,y)=>x+y,0n)]}
let [zz,gg]=contract();let xxx=0n;for(let i=0;i<L;i++)for(let j=0;j<L;j++)xxx+=contract(i,j)[0];if(z!==zz||g!==2n*gg||xx!==xxx)throw Error("alternate mismatch");}
alt();
// Rank exact proof replay:
const cases=[
{L:21,h:4,U:tileU,name:"O441h4 tile"},
{L:12,h:4,U:-593301773275613n,name:"O144h4"},
{L:11,h:4,U:-498571204194602n,name:"O121h4"},
{L:11,h:3.5,U:-440510254256853n,name:"O121h3.5"},
{L:8,h:3,U:-202492375512896n,name:"O64h3"},
{L:12,h:2.5,U:-391188279325350n,name:"O144h2.5"}];
function maxEdges(r){let k=0;while(k*k<4*r)k++;return 2*r-k}
function beta(B,r){let m=maxEdges(r);if(r===2)return 2n*B+4n;return [B*BigInt(maxEdges(r+2)),B*BigInt(m+1)+4n*BigInt(4*r-2*m)].reduce((a,b)=>a<b?a:b)}
function pass(x,k,h2,B){let d0=1n,d1=x;if(d1<=0n)return false;for(let r=2;r<=k;r+=2){let d2=(x+BigInt((h2-4)*r)*S)*d1-beta(B,r-2)*S*S*d0;if(d2<=0n)return false;d0=d1;d1=d2}return true}
function ceil12(n,d){return (n*S+d-1n)/d}
let output=[];for(let c of cases){let N=c.L*c.L,B=BigInt(2*c.L*(c.L-1)),delta=-BigInt(c.h*2)*BigInt(N)*S/2n-c.U,rows=[];for(let k=0;k+2<=N;k+=2){let x=0n;if(k){if(delta<=0n||!pass(delta-1n,k,2*c.h,B))break;let lo=0n,hi=delta-1n;while(lo+1n<hi){let mid=(lo+hi)/2n;if(pass(mid,k,2*c.h,B))hi=mid;else lo=mid;}x=hi;if(pass(x-1n,k,2*c.h,B)||!pass(x,k,2*c.h,B))throw Error("binary bound");}
let g=delta-x;if(g<=0n)break;let b2=beta(B,k)*S*S;rows.push({k,x:x.toString(),g:g.toString(),B2:beta(B,k).toString(),n:b2,d:b2+g*g});}
let pn=1n,pd=1n;for(let i=rows.length-1;i>=0;i--){let r=rows[i];pn*=r.n;pd*=r.d;r.p1scaled=ceil12(r.n,r.d).toString();r.pnestscaled=ceil12(pn,pd).toString();delete r.n;delete r.d}
output.push({name:c.name,N,B:B.toString(),delta:delta.toString(),rows})}
console.log(JSON.stringify(output,null,2));
```

## Additional immutable provenance and literal replay
Official immutable source commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16 in quantum-many-body-leaderboard/quantum-many-body-leaderboard independently fetched all six and matched live and fork blobs exactly (18 total source reads):
[
  {
    "id": "square_441_O_4",
    "sha": "2bdf9cc66b49ffe74f2db9f97170eb1ba0ee3373"
  },
  {
    "id": "square_144_O_4",
    "sha": "d89bed65ba94c10ec92ac820be2d2ab533ff59b3"
  },
  {
    "id": "square_121_O_4",
    "sha": "b639c373edcddfd66c67e82d04a02e5f3413774a"
  },
  {
    "id": "square_121_O_3.5",
    "sha": "bb3dea3de1e1cd186aa0b25ae1fcc0061ee15191"
  },
  {
    "id": "square_64_O_3",
    "sha": "5127dd95ef41072cbc31c09ef174b7ed650f3f31"
  },
  {
    "id": "square_144_O_2.5",
    "sha": "617a216c6095610cd1fbedd1b90cf4b6ebc1aa86"
  }
]
Existing U proof blobs freshly verified: O144 h4/h2.5 audit 5e63af0f0918786de8571b920e22844dce02b698; O121 h4 audit 7ccd29ad38bc4be7df9432a331b8bde342242356; O121 h3.5 audit acc3d53e6c3ce04663b99c163b804128dba1c312; O64 h3 audit eef617a1c8d3b95955fbf044bae6190383425ffe. Current CERTIFIED_FINITE_VARIATIONAL_UPPERS.md blob d561c0e98706d84e9916b8eeefc83716ce91515c. Underlying mechanisms: research/certified-heg3d-balanced-SC38-54-66-114-unconditional-HF-depletion (actual register path case-sensitive: research/certified-HEG3D-balanced-SC38-54-66-114-unconditional-HF-depletion), research/certified-j1j2-square64-near-ideal-hamming-tails, research/methods/certificate-router-v3-poles-and-observables. No claim first publication. The primary tile has exactly TEN D4 representatives and orbit sum49.
Literal replay, execute separately from above code:
```js
function isoper(r){let k=0;while(k*k<4*r)k++;return 2*r-k}
const all=[];for(let L of [3,4]){let N=L*L,edges=[];for(let x=0;x<L;x++)for(let y=0;y<L;y++){let i=x*L+y;if(x+1<L)edges.push((1<<i)|(1<<(i+L)));if(y+1<L)edges.push((1<<i)|(1<<(i+1)))}let B=edges.length,m=Array(N+1).fill(0),same=Array(N+1).fill(0),sums=Array(N-1).fill(0),cnt=0;const pc=i=>{let r=0;while(i){i&=i-1;r++}return r};const occupied=Array.from({length:1<<N},(_,s)=>edges.filter(e=>(s&e)===e).length);for(let s=0;s<(1<<N);s++){let r=pc(s);m[r]=Math.max(m[r],occupied[s]);let c=0,v=0;for(let e of edges){let j=s&e;if(j===0)v+=occupied[s|e];else if(j!==e)c++;}same[r]=Math.max(same[r],c);if(r<=N-2)sums[r]=Math.max(sums[r],v);cnt+=B;}for(let r=0;r<=N;r++){if(m[r]>isoper(r)||same[r]>4*r)throw Error("bound failure");if(r<=N-2){let max=Math.min(B*isoper(r+2),B*(isoper(r)+1)+4*(4*r-2*isoper(r)));if(sums[r]>max)throw Error("row failure");}}all.push({L,N,B,cnt,m,same,sums})}
const out=[];for(let L of [8,11,12,21]){let N=L*L,adj=Array.from({length:N},(_,i)=>{let x=Math.floor(i/L),y=i%L,a=[];if(x>0)a.push(i-L);if(x<L-1)a.push(i+L);if(y>0)a.push(i-1);if(y<L-1)a.push(i+1);return a}),B=N*2-2*L,ma=0,maS;for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let m=+adj[i].includes(j),deg=adj[i].length+adj[j].length,p=B-deg+m,c=new Map;for(let u of [i,j])for(let x of adj[u])if(x!==i&&x!==j)c.set(x,(c.get(x)||0)+1);let z=p*(m+1);for(let [x,n]of c)z+=n*(adj[x].length-n);if(z>ma){ma=z;maS=[i,j]}}if(ma!==2*B+4)throw Error("pair row mismatch");out.push({L,N,B,r2max:ma,maS,controls:N*(N-1)/2});}
console.log(JSON.stringify({all,out},null,2));
```
