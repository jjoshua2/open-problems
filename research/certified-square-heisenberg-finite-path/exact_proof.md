# Four verified finite square Heisenberg periodic lower transfers, credited FMP-engineer #344543

Identity: exact pinned QMBL data/Heisenberg/square_{N}_P.json, upstream 8f93cdc52874c5da118c520485f6ce9b5d2eda16 current main byte-identical. S=1/2 J=1 square nearest-neighbor PBC; no extra couplings. Raw total =4N*physical S.S/site, not TDL per-site. Four actual square ordinary tori L divisible by24. Exact current ledger comparator physical -16875532787/25000000000 = -.67502131148 (SOS-W-STRICT70, registry source blob d9c253ed2cbda6e6377bdc020836ac4597606714, commit 538a30d65a329926e1b278880508f0200f6bdf30, local current index). Source metadata rows are statistical SSE QMC values, even if labeled "exact", not deterministic rigorous lower; don't use them as cert. Original exact source #344543 FMP-engineer/open-math-agents branch physics-square-heisenberg-lower head 6cf0b7169c588a16da44f5da8730a2e9a47a9d15, run.py blob 505625a8537e4ee4f74c06ffc3eff1594dbdf064, README f0faa8e1669afd074c189d133fddc14999853a23, claim 465f1d668f00ac67c453c1aa0b43653829dfe1d7; Apache LICENSE d645695673349e3947e8e5ae42332d0ac3164cd7 and NOTICE beec8fdffac2c6d8cf70589cb7cd1011a4a9fe2a. All pinned blobs copied into user's research repo without public refs. TDL full exact replay receipt 567adfa90f8dce1da70e641b61a0a048735696ab and analytic theorem audit 8a9a20827adbcb5b5966daa2a741a25a9e04d63d.

## Exact new finite floors
[
  {
    "L": 24,
    "instance": "Heisenberg/square_576_P",
    "charge": "1/1",
    "exact": "-30761395383341006079706461590301602501421748683/45666178258233878548574441631807433231369552688",
    "lower": "-673614403/1000000000",
    "storage_total": "-6062529627/3906250",
    "value": -0.673614403,
    "improvement": 0.00140690848
  },
  {
    "L": 48,
    "instance": "Heisenberg/square_2304_P",
    "charge": "353553391/500000000",
    "exact": "-15380366565340527468951259117365992880979307479092548997/22833089129116939274287220815903716615684776344000000000",
    "lower": "-673599901/1000000000",
    "storage_total": "-12124798218/1953125",
    "value": -0.673599901,
    "improvement": 0.00142141048
  },
  {
    "L": 72,
    "instance": "Heisenberg/square_5184_P",
    "charge": "353553391/500000000",
    "exact": "-15380366565340527468951259117365992880979307479092548997/22833089129116939274287220815903716615684776344000000000",
    "lower": "-673599901/1000000000",
    "storage_total": "-54561591981/3906250",
    "value": -0.673599901,
    "improvement": 0.00142141048
  },
  {
    "L": 96,
    "instance": "Heisenberg/square_9216_P",
    "charge": "341506351/500000000",
    "exact": "-15380339326115464436582384745675073784160268294278805317/22833089129116939274287220815903716615684776344000000000",
    "lower": "-168399677/250000000",
    "storage_total": "-48499106976/1953125",
    "value": -0.673598708,
    "improvement": 0.00142260348
  }
]
Official raw blobs / parameters:
[
  {
    "L": 24,
    "path": "data/Heisenberg/square_576_P.json",
    "sha": "cc2fab1cde799754cb1cc6cc1cd23118832e2b4c",
    "instance": "Heisenberg/square_576_P",
    "n": 576,
    "boundary": "P",
    "lattice": "square",
    "params": {},
    "rows": [
      {
        "energy": -1542.76839936,
        "sigma": 0.0000461,
        "method": "SSE QMC",
        "bound_type": "exact"
      },
      {
        "energy": -1542.7876608,
        "sigma": 0.001152,
        "method": "VMC",
        "bound_type": "extrapolated"
      },
      {
        "energy": -1541.922048,
        "sigma": 0.004608,
        "method": "VMC",
        "bound_type": "variational"
      },
      {
        "energy": -1542.38525391,
        "sigma": 0.0352863,
        "method": "VMC",
        "bound_type": "variational"
      }
    ]
  },
  {
    "L": 48,
    "path": "data/Heisenberg/square_2304_P.json",
    "sha": "6769000296c25b9f9659603b0c9872d7d44cfed9",
    "instance": "Heisenberg/square_2304_P",
    "n": 2304,
    "boundary": "P",
    "lattice": "square",
    "params": {},
    "rows": [
      {
        "energy": -6169.76861184,
        "sigma": 0.000276,
        "method": "SSE QMC",
        "bound_type": "exact"
      }
    ]
  },
  {
    "L": 72,
    "path": "data/Heisenberg/square_5184_P.json",
    "sha": "b0bf6a0fcde057400335a2399e41ff201150c037",
    "instance": "Heisenberg/square_5184_P",
    "n": 5184,
    "boundary": "P",
    "lattice": "square",
    "params": {},
    "rows": [
      {
        "energy": -13881.6768384,
        "sigma": 0.000622,
        "method": "SSE QMC",
        "bound_type": "exact"
      }
    ]
  },
  {
    "L": 96,
    "path": "data/Heisenberg/square_9216_P.json",
    "sha": "4528ddca51bb714c5739475fc42d20a9bb87485e",
    "instance": "Heisenberg/square_9216_P",
    "n": 9216,
    "boundary": "P",
    "lattice": "square",
    "params": {},
    "rows": [
      {
        "energy": -24678.4035226,
        "sigma": 0.00111,
        "method": "SSE QMC",
        "bound_type": "exact"
      }
    ]
  }
]

## Finite theorem audit
This is not substitution of L into limiting 2/pi argument. For L>=24 source ordinary/reflection support lies in 22x22 patch (max coordinate span21 <L-1), so every local Pauli product support embeds injectively. Full square lattice on each target has exactly 2L² bonds; periodic reflection theta(x,y)=(21−x,y) mod L maps lattice onto itself, two matching seams cross half-volume each containing L bonds, cut size2L. Thermal reflection positivity alternative directly holds for finite ground projector. Every translated stationarity triple within interior [1,20] and incident neighbor sites within [0,21], explicitly checked for all 320 triples and all target finite tori. All 484 wave operator pairs' inner-commutator/outer-shift supports have max span8 and shifts7; exact finite modulo candidate displacement set equals distinct infinite shifts, no extra alias or unexpected wrap bond. For each compatible period n=12 or24, actual residues q.x mod n occur L²/n times (gcd(qx,qy,n)=1), so finite correlation weights exactly source integer C(h). Every source form/identity thus valid independently at L=24,48,72,96. Exact 17 geometry examples (only compatible waves admissible) recorded:
[{"L":24,"N":576,"edges":1152,"reflection_cut":48,"compatibleWaves":[[1,0,24],[1,1,24],[1,1,12],[5,1,24],[5,5,24]],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":26,"N":676,"edges":1352,"reflection_cut":52,"compatibleWaves":[],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":28,"N":784,"edges":1568,"reflection_cut":56,"compatibleWaves":[],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":30,"N":900,"edges":1800,"reflection_cut":60,"compatibleWaves":[],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":32,"N":1024,"edges":2048,"reflection_cut":64,"compatibleWaves":[],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":36,"N":1296,"edges":2592,"reflection_cut":72,"compatibleWaves":[[1,1,12]],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":40,"N":1600,"edges":3200,"reflection_cut":80,"compatibleWaves":[],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":44,"N":1936,"edges":3872,"reflection_cut":88,"compatibleWaves":[],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":48,"N":2304,"edges":4608,"reflection_cut":96,"compatibleWaves":[[1,0,24],[1,1,24],[1,1,12],[5,1,24],[5,5,24]],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":52,"N":2704,"edges":5408,"reflection_cut":104,"compatibleWaves":[],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":56,"N":3136,"edges":6272,"reflection_cut":112,"compatibleWaves":[],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":60,"N":3600,"edges":7200,"reflection_cut":120,"compatibleWaves":[[1,1,12]],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":64,"N":4096,"edges":8192,"reflection_cut":128,"compatibleWaves":[],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":72,"N":5184,"edges":10368,"reflection_cut":144,"compatibleWaves":[[1,0,24],[1,1,24],[1,1,12],[5,1,24],[5,5,24]],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":80,"N":6400,"edges":12800,"reflection_cut":160,"compatibleWaves":[],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":88,"N":7744,"edges":15488,"reflection_cut":176,"compatibleWaves":[],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8},{"L":96,"N":9216,"edges":18432,"reflection_cut":192,"compatibleWaves":[[1,0,24],[1,1,24],[1,1,12],[5,1,24],[5,5,24]],"patchSpan":21,"stationaritySpan":21,"kernelSpan":8}]

Original exact A,B,S from source replay, re-reconstructed once more and exact Gram subset groups 24,12,0 verified. All preserved exact integers. For full witness original L1 residual S, replace asymptotic charge 2/pi with finite certified c_L. Every residual key decoded from stride44 with signed y correction; first failed unsigned decode retained. Across 42,826 matching labels (21,998 supports), independent finite lifted path test verifies every word at L48/L72 has at least two copies, and every word at L96 has at least four. For each explicit translation d from support pair difference, adjacent copies meet at exactly one site before and after reduction modulo L; nonadjacent copies disjoint both before and after modulo. Each copy is an actual physical same expectation word after proper axis permutations (axis signs occur twice); select axes successively to make unique neighbor overlap distinct, so only adjacent copies anticommute. This is exact finite torus overlap proof, not infinite no-wrap assumption. At L24 four labels unresolved by finite pair fallback, so use universal trivial |m|≤1 for every residual label to avoid unsupported weighted reduction. Exact finite paths hist receipt 1e69cf871af5d2a716e6f91550e44bdacb6dee93 and reproducible script aaad33a6db9303a8948f469616d36d23ff2c99d3.

For even n path operators P_1..P_n use Hermitian involutions C_j=i^j P_0..P_j with one extra endpoint P_0 (or equivalently build Clifford algebra directly from path commutation; the chain of n P_j admits representation P_j=i C_{j-1}C_j with n+1 Clifford involutions, preserving all algebra relations). A direct norm proof valid without an available physical extra P_0: let P_1..P_n, n even, append external auxiliary Hermitian involution A on an independent qubit; construct C_0=A tensor W, where W is suitable product of alternating P_j such that it anticommutes with P_1 and commutes with P_j,j>1; since n even choose W=P_2 P_4 ... P_n (commuting), then [W,P_j] signs: P_1 adjacent only P_2 -> anticommutes; odd interior P_j adjacent two even -> commutes; P_j even -> commutes. C_0=W (Hermitian involution; overlapping product commutes among evens) already suffices. Define C_j=i^j C_0 P_1..P_j. Direct Clifford pairwise anticommutation follows from path commutation; C_j Hermitian involutions. P_j=-i C_{j-1} C_j. Real skew nearest path matrix orthogonal reduction gives ||sum P_j|| ≤ sum positive singular values 2cos(kπ/(n+2)), k=1..n/2. Divide by n; for n=2 exact charge sqrt2/2, for n=4 (1+sqrt3)/4. Outward rational checks use 707106782/1e9 (2c²≥1) and 683012702/1e9 ((4c−1)²≥3, positive). Each physical finite word expectation <= uniform charge derived from exact explicit finite path. Then exact lower -3(A+c_L*S)/(2B) and downward decimal floor1e-9. No asymptotic Riemann sum used in finite floors.

## Negative subsets and unfinished tighter weighting
Exact repaired all-wave totals agree source; setting incompatible wave Gram factors to zero is positive valid but destroys cancellations; n12-only and no-wave as-is exact totals / L1 and min possible cap16 path-charge screens:
[
  {
    "group": "12",
    "A": "656194865308189942560438741193911724846935441408",
    "B": "1531089871041077592777342035195262078930857851648",
    "S": "2240599158944467001255564359836131585957789592064",
    "best_possible_capped_path_charge": "651878289/1000000000",
    "best_possible_computed_lower": "-12403082879154774242319591139530875996952865704519657999/5980819808754209346786492324981492495823663483000000000",
    "value": -2.0738098246999863
  },
  {
    "group": "0",
    "A": "656194865308189942560438741193911724846935441408",
    "B": "1531092071089408326920716246128161562491254472704",
    "S": "2240606669763868014303695376348810388496669736960",
    "best_possible_capped_path_charge": "651878289/1000000000",
    "best_possible_computed_lower": "-577564889913223375810018990570475209484057757/278504025316471293430498234761791820800000000",
    "value": -2.0738116415262637
  }
]
The ideal zero-residual number is NOT a certified bound; even optimistically assigning every residual cap16 charge .651878289 gives floor <−2.073, dominated. No such finite row from the unchanged incomplete-wave witness. Full re-repair log with exact all-group contraction, original failed per-label weight continuation (missing helper mod after totals; not used in four uniform proofs), and exact uniform arithmetic:
SOURCE 192986 505625a8537e4ee4f74c06ffc3eff1594dbdf064
form dimensions [312, 301, 324, 313, 629, 170, 160, 160, 151, 316, 276, 472, 277, 92, 77, 44, 44, 44, 44, 44] moments 42828 entries 7942134
decoded trial bound -0.7231959176580148
repair round 0 trial bound -0.6749450413059165
repair round 1 trial bound -0.6737349275311144
repair round 2 trial bound -0.6736776642079456
repair round 3 trial bound -0.6736656030127339
repair round 4 trial bound -0.6736144023943907
GROUP 24 A 656194865308189942560438741193911724846935441408 B 1461317704263484113554382132217837863403825686016 S 48236203084853806632439399189128516728530496 L1 -0.6736144025320215 IDEAL -0.673564889476499
GROUP 12 A 656194865308189942560438741193911724846935441408 B 1531089871041077592777342035195262078930857851648 S 2240599158944467001255564359836131585957789592064 L1 -2.8379725570416294 IDEAL -0.6428703608972391
GROUP 0 A 656194865308189942560438741193911724846935441408 B 1531092071089408326920716246128161562491254472704 S 2240606669763868014303695376348810388496669736960 L1 -2.8379758374141226 IDEAL -0.6428694371475241
RATIONAL CHARGES [(0, '1'), (2, '707106799/1000000000'), (4, '683012721/1000000000'), (6, '167805817/250000000'), (8, '664218959/1000000000'), (10, '659575431/1000000000'), (12, '164067619/250000000'), (14, '130759581/200000000'), (16, '651878289/1000000000')]
MATCHINGS 42826 distinct supports 21998
Traceback (most recent call last):
  File "<string>", line 14, in <module>
  File "finite_weighted.py", line 109, in <module>
  File "finite_weighted.py", line 78, in bestpath
NameError: name 'mod' is not defined

Both source replay and geometry/path pass independently complete. No claim of weighted refinement, no claim L24 charge2 or charge4. Four rows use exact uniform conservative charge only. No public refs edited.
