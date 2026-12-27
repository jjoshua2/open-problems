# Independent FULL PASS: SC14 r_s=.9 even momentum complement, odd nonwins
Separate independent hosted JS reviewer, 2026-12-27. No VM, registry/public edits. Author frozen notes SC14_rs09_K14_spectator_Schur_20261227.md and SC14_rs09_odd_nonwins_20261227.md. Audit independently enumerates all determinants, both oriented direct operators and signed matrix elements in reverse determinant order, rather than author's excitation templates and direct-minus-exchange shortcut. Exact 10^18 directed intervals for fixed-rank results, 10^15 for selected mixed-rank controls to replay identical conservative matrix proof. All 12 even orbit representatives pass .9. This proves the within-even sector result only; no full ground claim.

## Source/donor/energy
Official source quantum-many-body-leaderboard/quantum-many-body-leaderboard immutable 8f93cdc52874c5da118c520485f6ce9b5d2eda16 and live .6/.9/1/2/3/4 identical exact SHA 08a58723325adeec67d3bf44093a9ee07e471318 /16d15c4d2aac6cb81d762dbaebff47ea70fbb9a3 /f573cf8dcb51e77e695b67a794271d3669b7008b /52b1cd27e4ae0f99410365b7831873328eb585d9 /f3ccd62ccffadd4ecc20026500d93d992afa0274 /c7326eef430e911403904bb4dcc3e68e3c2f5a69; actual SC neutral cubic Gamma14, periodic, fixed 7+7. Active normalized CSV blob 8b12cd106bac991a66b90c3c6e5af5c1b8adad79 confirms independently audited lower donor rs2 −402003/500000 (archive registry JSON blob a2dc0e59f78f2b97bd2acbcc8285f5479100398d at commit7385006fffc80adbb25f567c55e91aea890b26de, exact source SHA, same geometry and scale), rs3 −794801/500000, rs4 −200963/125000. Inherited audited .6 variational moments from blob4ca6488ff1026eeb535cccc1a06563f2976d2d62 N=1043177817425054333457294, K=12643977891931902500362596, exact tight U6=31042483647566 ticks, k6=3632587997352 ticks from blob70e8e64264ceed8314470f6bd3c3aedaea9f2b4e. Floor k6*K/N=44029274359369. Dilation E_trial(r)=(.6/r)E_trial(.6)+((.6/r)^2−.6/r)T_trial(.6), negative last coefficient uses lower T, exact outward ceil. Independent U(.9)=10.910705907407, U(1)=8.058464342292. P0 state from audited prior SC14 rs=.7 direct archive and rs=.8 signed Schur independent README b3d491c87e0c51d886ae34e270dd514d5181cead; no need optimize or replay old variational integrals. Nominal MC not premise. Independent 70-digit Machin π and integer cube bracket with L0=(56π/3)^(1/3), k=.1=200π²/L0², v=.1=10/(π L0) gives k ticks[130773167904673,130773167904674], v ticks[819303063920,819303063921]. Using previously audited xi floor−2.837297480 gives Ewald self lower −51120767329624 ticks. Author conservative constants valid. Donor H(r)=(1−r/s)T(r)+(s/r)H(s) exact unitary dilation; lower aK+b, E=U+.005, all positive a. At .9 D14 negative, D16 positive; same for rs1. Exact computed ticks below. No global lower or gap inferred by density smoothness.

## Independent census and domain
Recursive complete 7-orbital subsets within [-1,1]^3 with integer kinetic K≤8 yield counts K6/K7/K8 1/72/1050. Completeness outside cube: any |coordinate|≥2 has norm²≥4; other six distinct states fill min norm sum 5, so K≥9. Hence these are all one-species states ≤8. Kmin12 unique HF (two closed shells), K13 odd, 144 states/38 momentum sectors; K14 even 7284 states/201 sectors. Integer momentum parity sum equals K modulo2. All absolute canonical type multiplicities and dimensions match. Independent cubic map test of every member and 48 signed permutations, 349632 K14 maps and 6912 K13 maps, exact; these are physical unitary symmetries preserving kinetic, SUM momentum, Ewald pair potential, and HF up to phase. P0 HF determinant excluded only in restricted orthogonal compression. All even sectors absent K14 have K≥16 unless P0 unique HF excluded. Explicit previous P0 trial lies below E. Finite smooth plane-wave P is in periodic 3D Coulomb Hamiltonian domain; multiplication by local r^-1 is L² for bounded smooth wavefunction on compact torus (local transverse integrability), finite P offdiag bounded. H has compact resolvent via infinitesimal form-bound relative to kinetic on compact configuration space, enabling minmax. Complement donor quadratic form lower positive after complete K14 P. Complete square yields sufficient Schur positivity H_PP−E−B*D^-1 B≥0; no need solve Q.

## Independent finite and infinite grouped Gram
For each unordered parent removed pair p<q, explicitly enumerate u in first spin cube and w fixed by momentum conservation; generate both direct orientations when same spin, canonical sort (u,w), signed parity for permutation and exact rational sum of 1/d² (independent of author's direct-exchange formula). Opposite spins unique orientation. Ignore original occupied outputs (single replacements with nonzero coefficient impossible by momentum/spin; unchanged pair terms handled in diagonal exchange). Independent reverse-sorted Fock determinant order, literal removal/insertion signs. Internal matrix exact Hermitian including K14 complete selection, no HF couplings included in compressed space. Finite children with a low orbital (C=[−1,1]^3) explicitly mapped by sorted full determinant; all others have exactly 12 low spectators, so each child's parent group uniquely identified by them. Cache pair-pair kernel only for identical spin, summed momentum and spectator rank; outgoing Coulomb amplitude rational, signed, denominators exact Kchild. High/high insertion signs depend only on common spectator, cancel in product; annihilation signs retained. This is exact regrouping of finite Gram, not ignoring any cross-parent interference. Using common v_u² for whole finite PSD Gram upper valid in Loewner order; no elementwise signing shortcut. Directed 10^18 floor/ceil, internal H_PP exact kinetic/self/exchange lower diagonal, signed offdiag intervals, subtract Gram upper and max abs interval offdiag. All count and margin controls passed.

Omitted children outside R4 have at least one |component|≥5, other |component|≥3 since pair sum component ≤2; both high, unique same 12-spectator group. For each child with at most M_g compatible parent components, |Σ a_i x_i|²≤M_gΣ|a_i|²|x_i|². For same-spin |direct−exchange|²≤direct²+exchange² since both positive unsigned; two orientations count exactly two squared terms, unlike spin one. Parent momentum coords ≤1 and literal all-pair max displacement²≤8 for K14, ≤9 selected mixed, K13≤5. Transfer outside cube m∞≥4; |d|²≥m², Kchild=Kp+2|d|²+2d·(p−q)≥Kp+2m²−ceil(2√dist)m by Cauchy and monotonic polynomial for m≥4. For fixed K14 use c=6 and K≥16 parity, fixed K13 c=6+K≥15; mixed initial bound uses Kp≥13,c=7, refined uses actual Kp,c≤6. D(K)>0 termwise. Exact m4..64 shell count24m²+2, coefficients ≤v_u²/m⁴. Exact guard at m65 D≥a m²/2; derivative a(3m−c)>0, then ≤52v_u²/(a m⁴), sum tail≤1/(3*64³). Independent directed tail per pair; each parent's diagonal tail = sum over 91 holes of M_g × per-hole tail (conservative if mixed common). Finite/omitted disjoint. All matrix rows and every low/high child-link count match author's at rounded precision.

## Results and scope
Global even momentum complement HF⊥ lower E10.915705907407. Every even sector distinct from P0 excluded below P0 U. Codim1 yields exactly one eigenvalue below E in entire even subspace; eigenvector has nonzero HF overlap hence total momentum P0 and S0 (commuting S², translation and HF singlet). SU2 extends from fixed M0 because N14 even every S irrep has M0; within even only. Gap≥.005 Ha to all other even levels. **No claim global ground is even**: odd unresolved. rs1 ten passing even reps exclude those represented momenta relative same P0 U, missing even sectors K≥16 too; P0/110 negative conservative margins not proof physical sector failure. No spin/ground claim at 1. No phase inference.

Three odd donors s2/3/4 and three reps independent exact signed direct grouped R4 all negative Gersh. Independently summed exact rational coupling-square ranking K15 candidates with each orientation cancellation before squaring; available counts 498,1370,1764; selected 32,96,128, exact cutoff ties match. Matrix after mixed ranks baseline and refined per-hole tails all minDiag/minGersh and tail values EXACT match author at 1e15. Refined 111 conservative midpoint matrix has exactly three negative 2x2 minors; independent parent ordering differs, but one minor has exactly the author's entries 2813420827657,63964791190131, off35654632398911 and determinant −1091292935730428430563732854. Another stronger negative listed. This proves the selected conservative Hermitian lower matrix not PSD, not that actual Schur or sector floor fails. Others negative Gersh merely failed sufficient test. No odd proof or impossibility conclusion; no float-only diagnostic promoted. All values below are independently computed integer ticks (1e18 fixed-rank, 1e15 selected mixed).

## Exact output receipts
```json
{
  "anchors": [
    {
      "r": "9",
      "T": "44029274359369",
      "U": "10910705907407",
      "a": "887965954907",
      "b": "-1786680000000",
      "E": "10915705907407",
      "D14": "-270862538709",
      "D16": "1505069371105"
    },
    {
      "r": "10",
      "T": "44029274359369",
      "U": "8058464342292",
      "a": "653865839523",
      "b": "-1608012000000",
      "E": "8063464342292",
      "D14": "-517354588970",
      "D16": "790377090076"
    }
  ],
  "census": [
    {
      "types": {
        "2,1,1": [
          24,
          80
        ],
        "1,1,0": [
          12,
          188
        ],
        "3,2,1": [
          48,
          10
        ],
        "2,2,2": [
          8,
          21
        ],
        "3,1,0": [
          24,
          30
        ],
        "2,2,0": [
          12,
          50
        ],
        "2,0,0": [
          6,
          124
        ],
        "0,0,0": [
          1,
          276
        ],
        "4,2,0": [
          24,
          1
        ],
        "3,3,0": [
          12,
          2
        ],
        "4,1,1": [
          24,
          2
        ],
        "4,0,0": [
          6,
          4
        ]
      },
      "maps": 349632,
      "count": 7284,
      "sectors": 201
    },
    {
      "types": {
        "2,1,0": [
          24,
          2
        ],
        "1,1,1": [
          8,
          6
        ],
        "1,0,0": [
          6,
          8
        ]
      },
      "maps": 6912,
      "count": 144,
      "sectors": 38
    }
  ],
  "rs09": [
    {
      "sh": "0,0,0",
      "n": 276,
      "lowChildren": 388032,
      "lowLinks": 512472,
      "highLinks": 10713312,
      "inside": 6216,
      "excludedHF": 264,
      "Knext": 75720,
      "groups": 22770,
      "groupPairs": 28278,
      "maxWeight": 121,
      "maxGroup": 12,
      "maxDist": 8,
      "tail": "2669346298075007",
      "minDiag": "2012185156319176529",
      "minGersh": "452642340165398883",
      "badRows": 0
    },
    {
      "sh": "1,1,0",
      "n": 188,
      "lowChildren": 275958,
      "lowLinks": 350496,
      "highLinks": 7276288,
      "inside": 3912,
      "excludedHF": 0,
      "Knext": 50284,
      "groups": 15540,
      "groupPairs": 19116,
      "maxWeight": 131,
      "maxGroup": 12,
      "maxDist": 8,
      "tail": "2669346298075007",
      "minDiag": "2071755677146335009",
      "minGersh": "398277196977607264",
      "badRows": 0
    },
    {
      "sh": "2,0,0",
      "n": 124,
      "lowChildren": 189932,
      "lowLinks": 232300,
      "highLinks": 4798288,
      "inside": 2212,
      "excludedHF": 0,
      "Knext": 33304,
      "groups": 10385,
      "groupPairs": 12408,
      "maxWeight": 114,
      "maxGroup": 12,
      "maxDist": 8,
      "tail": "2669346298075007",
      "minDiag": "2030727179992487737",
      "minGersh": "1360840802315797495",
      "badRows": 0
    },
    {
      "sh": "2,1,1",
      "n": 80,
      "lowChildren": 126420,
      "lowLinks": 150480,
      "highLinks": 3087764,
      "inside": 1238,
      "excludedHF": 0,
      "Knext": 20958,
      "groups": 6749,
      "groupPairs": 7913,
      "maxWeight": 117,
      "maxGroup": 6,
      "maxDist": 6,
      "tail": "2669346298075007",
      "minDiag": "2085626578985687218",
      "minGersh": "1184222665380185676",
      "badRows": 0
    },
    {
      "sh": "2,2,0",
      "n": 50,
      "lowChildren": 82137,
      "lowLinks": 94538,
      "highLinks": 1928904,
      "inside": 634,
      "excludedHF": 0,
      "Knext": 13070,
      "groups": 4277,
      "groupPairs": 4867,
      "maxWeight": 108,
      "maxGroup": 4,
      "maxDist": 6,
      "tail": "2669346298075007",
      "minDiag": "2048907562043420230",
      "minGersh": "1550624157108559582",
      "badRows": 0
    },
    {
      "sh": "2,2,2",
      "n": 21,
      "lowChildren": 36202,
      "lowLinks": 40014,
      "highLinks": 807744,
      "inside": 204,
      "excludedHF": 0,
      "Knext": 5304,
      "groups": 1821,
      "groupPairs": 2013,
      "maxWeight": 103,
      "maxGroup": 3,
      "maxDist": 5,
      "tail": "2669346298075007",
      "minDiag": "2061499099263606911",
      "minGersh": "1738346841017734931",
      "badRows": 0
    },
    {
      "sh": "3,1,0",
      "n": 30,
      "lowChildren": 50570,
      "lowLinks": 56954,
      "highLinks": 1154324,
      "inside": 310,
      "excludedHF": 0,
      "Knext": 7602,
      "groups": 2590,
      "groupPairs": 2887,
      "maxWeight": 103,
      "maxGroup": 4,
      "maxDist": 6,
      "tail": "2669346298075007",
      "minDiag": "2101348713696772097",
      "minGersh": "1759521960590528153",
      "badRows": 0
    },
    {
      "sh": "3,2,1",
      "n": 10,
      "lowChildren": 17894,
      "lowLinks": 19136,
      "highLinks": 383712,
      "inside": 60,
      "excludedHF": 0,
      "Knext": 2448,
      "groups": 882,
      "groupPairs": 940,
      "maxWeight": 97,
      "maxGroup": 3,
      "maxDist": 5,
      "tail": "2669346298075007",
      "minDiag": "2106085554624706025",
      "minGersh": "1946606195236755307",
      "badRows": 0
    },
    {
      "sh": "3,3,0",
      "n": 2,
      "lowChildren": 3820,
      "lowLinks": 3860,
      "highLinks": 76404,
      "inside": 2,
      "excludedHF": 0,
      "Knext": 464,
      "groups": 181,
      "groupPairs": 183,
      "maxWeight": 92,
      "maxGroup": 2,
      "maxDist": 5,
      "tail": "2669346298075007",
      "minDiag": "2154494068213151580",
      "minGersh": "2121492160847255716",
      "badRows": 0
    },
    {
      "sh": "4,0,0",
      "n": 4,
      "lowChildren": 7492,
      "lowLinks": 7708,
      "highLinks": 153288,
      "inside": 12,
      "excludedHF": 0,
      "Knext": 972,
      "groups": 361,
      "groupPairs": 370,
      "maxWeight": 94,
      "maxGroup": 4,
      "maxDist": 5,
      "tail": "2669346298075007",
      "minDiag": "2127678975258097202",
      "minGersh": "2029567756909289588",
      "badRows": 0
    },
    {
      "sh": "4,1,1",
      "n": 2,
      "lowChildren": 3820,
      "lowLinks": 3868,
      "highLinks": 76396,
      "inside": 2,
      "excludedHF": 0,
      "Knext": 472,
      "groups": 181,
      "groupPairs": 183,
      "maxWeight": 92,
      "maxGroup": 2,
      "maxDist": 5,
      "tail": "2669346298075007",
      "minDiag": "2150988241540413452",
      "minGersh": "2112065967046246042",
      "badRows": 0
    },
    {
      "sh": "4,2,0",
      "n": 1,
      "lowChildren": 1944,
      "lowLinks": 1944,
      "highLinks": 38190,
      "inside": 0,
      "excludedHF": 0,
      "Knext": 240,
      "groups": 91,
      "groupPairs": 91,
      "maxWeight": 91,
      "maxGroup": 1,
      "maxDist": 5,
      "tail": "2669346298075007",
      "minDiag": "2133046516635607647",
      "minGersh": "2133046516635607647",
      "badRows": 0
    }
  ],
  "rs1": [
    {
      "sh": "0,0,0",
      "n": 276,
      "lowChildren": 388032,
      "lowLinks": 512472,
      "highLinks": 10713312,
      "inside": 6216,
      "excludedHF": 264,
      "Knext": 75720,
      "groups": 22770,
      "groupPairs": 28278,
      "maxWeight": 121,
      "maxGroup": 12,
      "maxDist": 8,
      "tail": "3088676113902510",
      "minDiag": "778352660861065569",
      "minGersh": "-886810818849713843",
      "badRows": 192
    },
    {
      "sh": "1,1,0",
      "n": 188,
      "lowChildren": 275958,
      "lowLinks": 350496,
      "highLinks": 7276288,
      "inside": 3912,
      "excludedHF": 0,
      "Knext": 50284,
      "groups": 15540,
      "groupPairs": 19116,
      "maxWeight": 131,
      "maxGroup": 12,
      "maxDist": 8,
      "tail": "3088676113902510",
      "minDiag": "810203154207984608",
      "minGersh": "-458422650130531271",
      "badRows": 2
    },
    {
      "sh": "2,0,0",
      "n": 124,
      "lowChildren": 189932,
      "lowLinks": 232300,
      "highLinks": 4798288,
      "inside": 2212,
      "excludedHF": 0,
      "Knext": 33304,
      "groups": 10385,
      "groupPairs": 12408,
      "maxWeight": 114,
      "maxGroup": 12,
      "maxDist": 8,
      "tail": "3088676113902510",
      "minDiag": "801898480760368773",
      "minGersh": "198863784205379021",
      "badRows": 0
    },
    {
      "sh": "2,1,1",
      "n": 80,
      "lowChildren": 126420,
      "lowLinks": 150480,
      "highLinks": 3087764,
      "inside": 1238,
      "excludedHF": 0,
      "Knext": 20958,
      "groups": 6749,
      "groupPairs": 7913,
      "maxWeight": 117,
      "maxGroup": 6,
      "maxDist": 6,
      "tail": "3088676113902510",
      "minDiag": "871409422435300848",
      "minGersh": "360790678739342500",
      "badRows": 0
    },
    {
      "sh": "2,2,0",
      "n": 50,
      "lowChildren": 82137,
      "lowLinks": 94538,
      "highLinks": 1928904,
      "inside": 634,
      "excludedHF": 0,
      "Knext": 13070,
      "groups": 4277,
      "groupPairs": 4867,
      "maxWeight": 108,
      "maxGroup": 4,
      "maxDist": 6,
      "tail": "3088676113902510",
      "minDiag": "824470360419724843",
      "minGersh": "387334408305411067",
      "badRows": 0
    },
    {
      "sh": "2,2,2",
      "n": 21,
      "lowChildren": 36202,
      "lowLinks": 40014,
      "highLinks": 807744,
      "inside": 204,
      "excludedHF": 0,
      "Knext": 5304,
      "groups": 1821,
      "groupPairs": 2013,
      "maxWeight": 103,
      "maxGroup": 3,
      "maxDist": 5,
      "tail": "3088676113902510",
      "minDiag": "840895175133956852",
      "minGersh": "559106895932228432",
      "badRows": 0
    },
    {
      "sh": "3,1,0",
      "n": 30,
      "lowChildren": 50570,
      "lowLinks": 56954,
      "highLinks": 1154324,
      "inside": 310,
      "excludedHF": 0,
      "Knext": 7602,
      "groups": 2590,
      "groupPairs": 2887,
      "maxWeight": 103,
      "maxGroup": 4,
      "maxDist": 6,
      "tail": "3088676113902510",
      "minDiag": "914921137938594814",
      "minGersh": "647322492622697598",
      "badRows": 0
    },
    {
      "sh": "3,2,1",
      "n": 10,
      "lowChildren": 17894,
      "lowLinks": 19136,
      "highLinks": 383712,
      "inside": 60,
      "excludedHF": 0,
      "Knext": 2448,
      "groups": 882,
      "groupPairs": 940,
      "maxWeight": 97,
      "maxGroup": 3,
      "maxDist": 5,
      "tail": "3088676113902510",
      "minDiag": "934429677000072696",
      "minGersh": "786788555029320658",
      "badRows": 0
    },
    {
      "sh": "3,3,0",
      "n": 2,
      "lowChildren": 3820,
      "lowLinks": 3860,
      "highLinks": 76404,
      "inside": 2,
      "excludedHF": 0,
      "Knext": 464,
      "groups": 181,
      "groupPairs": 183,
      "maxWeight": 92,
      "maxGroup": 2,
      "maxDist": 5,
      "tail": "3088676113902510",
      "minDiag": "997237186495730648",
      "minGersh": "973162310094949086",
      "badRows": 0
    },
    {
      "sh": "4,0,0",
      "n": 4,
      "lowChildren": 7492,
      "lowLinks": 7708,
      "highLinks": 153288,
      "inside": 12,
      "excludedHF": 0,
      "Knext": 972,
      "groups": 361,
      "groupPairs": 370,
      "maxWeight": 94,
      "maxGroup": 4,
      "maxDist": 5,
      "tail": "3088676113902510",
      "minDiag": "954926136012346725",
      "minGersh": "870796135349119464",
      "badRows": 0
    },
    {
      "sh": "4,1,1",
      "n": 2,
      "lowChildren": 3820,
      "lowLinks": 3868,
      "highLinks": 76396,
      "inside": 2,
      "excludedHF": 0,
      "Knext": 472,
      "groups": 181,
      "groupPairs": 183,
      "maxWeight": 92,
      "maxGroup": 2,
      "maxDist": 5,
      "tail": "3088676113902510",
      "minDiag": "991503742437635842",
      "minGersh": "957779327937122602",
      "badRows": 0
    },
    {
      "sh": "4,2,0",
      "n": 1,
      "lowChildren": 1944,
      "lowLinks": 1944,
      "highLinks": 38190,
      "inside": 0,
      "excludedHF": 0,
      "Knext": 240,
      "groups": 91,
      "groupPairs": 91,
      "maxWeight": 91,
      "maxGroup": 1,
      "maxDist": 5,
      "tail": "3088676113902510",
      "minDiag": "962304569627887274",
      "minGersh": "962304569627887274",
      "badRows": 0
    }
  ],
  "odd": [
    [
      {
        "sh": "1,0,0",
        "n": 8,
        "lowChildren": 13598,
        "lowLinks": 14752,
        "highLinks": 312456,
        "inside": 56,
        "excludedHF": 0,
        "Knext": 2120,
        "groups": 700,
        "groupPairs": 756,
        "maxWeight": 98,
        "maxGroup": 2,
        "maxDist": 5,
        "tail": "2974515514396109",
        "minDiag": "-774839534237706782",
        "minGersh": "-958228117249988376",
        "badRows": 8
      },
      {
        "sh": "1,1,1",
        "n": 6,
        "lowChildren": 10496,
        "lowLinks": 11124,
        "highLinks": 234312,
        "inside": 30,
        "excludedHF": 0,
        "Knext": 1590,
        "groups": 531,
        "groupPairs": 561,
        "maxWeight": 96,
        "maxGroup": 2,
        "maxDist": 5,
        "tail": "2974515514396109",
        "minDiag": "-759325992729015463",
        "minGersh": "-879617095845864701",
        "badRows": 6
      },
      {
        "sh": "2,1,0",
        "n": 2,
        "lowChildren": 3674,
        "lowLinks": 3722,
        "highLinks": 77958,
        "inside": 2,
        "excludedHF": 0,
        "Knext": 514,
        "groups": 181,
        "groupPairs": 183,
        "maxWeight": 92,
        "maxGroup": 2,
        "maxDist": 5,
        "tail": "2974515514396109",
        "minDiag": "-729015802029935006",
        "minGersh": "-734611069967408966",
        "badRows": 2
      }
    ],
    [
      {
        "sh": "1,0,0",
        "n": 8,
        "lowChildren": 13598,
        "lowLinks": 14752,
        "highLinks": 312456,
        "inside": 56,
        "excludedHF": 0,
        "Knext": 2120,
        "groups": 700,
        "groupPairs": 756,
        "maxWeight": 98,
        "maxGroup": 2,
        "maxDist": 5,
        "tail": "2348711793161933",
        "minDiag": "-252837431139803012",
        "minGersh": "-380442010351845926",
        "badRows": 8
      },
      {
        "sh": "1,1,1",
        "n": 6,
        "lowChildren": 10496,
        "lowLinks": 11124,
        "highLinks": 234312,
        "inside": 30,
        "excludedHF": 0,
        "Knext": 1590,
        "groups": 531,
        "groupPairs": 561,
        "maxWeight": 96,
        "maxGroup": 2,
        "maxDist": 5,
        "tail": "2348711793161933",
        "minDiag": "-250436229053835216",
        "minGersh": "-371969457792976226",
        "badRows": 6
      },
      {
        "sh": "2,1,0",
        "n": 2,
        "lowChildren": 3674,
        "lowLinks": 3722,
        "highLinks": 77958,
        "inside": 2,
        "excludedHF": 0,
        "Knext": 514,
        "groups": 181,
        "groupPairs": 183,
        "maxWeight": 92,
        "maxGroup": 2,
        "maxDist": 5,
        "tail": "2348711793161933",
        "minDiag": "-227374389755905740",
        "minGersh": "-228979278765829984",
        "badRows": 2
      }
    ],
    [
      {
        "sh": "1,0,0",
        "n": 8,
        "lowChildren": 13598,
        "lowLinks": 14752,
        "highLinks": 312456,
        "inside": 56,
        "excludedHF": 0,
        "Knext": 2120,
        "groups": 700,
        "groupPairs": 756,
        "maxWeight": 98,
        "maxGroup": 2,
        "maxDist": 5,
        "tail": "2143509131314011",
        "minDiag": "-251691851950921046",
        "minGersh": "-392176910119129470",
        "badRows": 8
      },
      {
        "sh": "1,1,1",
        "n": 6,
        "lowChildren": 10496,
        "lowLinks": 11124,
        "highLinks": 234312,
        "inside": 30,
        "excludedHF": 0,
        "Knext": 1590,
        "groups": 531,
        "groupPairs": 561,
        "maxWeight": 96,
        "maxGroup": 2,
        "maxDist": 5,
        "tail": "2143509131314011",
        "minDiag": "-248046050420854467",
        "minGersh": "-371961752224121063",
        "badRows": 6
      },
      {
        "sh": "2,1,0",
        "n": 2,
        "lowChildren": 3674,
        "lowLinks": 3722,
        "highLinks": 77958,
        "inside": 2,
        "excludedHF": 0,
        "Knext": 514,
        "groups": 181,
        "groupPairs": 183,
        "maxWeight": 92,
        "maxGroup": 2,
        "maxDist": 5,
        "tail": "2143509131314011",
        "minDiag": "-224125731584258012",
        "minGersh": "-226366207936532310",
        "badRows": 2
      }
    ]
  ],
  "mixed": {
    "sel": [
      {
        "type": "2,1,0",
        "avail": 498,
        "N": 32,
        "boundary": [
          [
            "1",
            "1"
          ],
          [
            "1",
            "1"
          ]
        ]
      },
      {
        "type": "1,1,1",
        "avail": 1370,
        "N": 96,
        "boundary": [
          [
            "1",
            "1"
          ],
          [
            "1",
            "1"
          ]
        ]
      },
      {
        "type": "1,0,0",
        "avail": 1764,
        "N": 128,
        "boundary": [
          [
            "13",
            "9"
          ],
          [
            "13",
            "9"
          ]
        ]
      }
    ],
    "base": [
      {
        "negative2": 64,
        "minor": {
          "i": 0,
          "j": 22,
          "d": "-1699183577016595870110224267577",
          "diag": [
            "-418648168477628",
            "4058700645770152"
          ],
          "off": "-3998157820261"
        },
        "maxTail": "584770513338492",
        "sh": "2,1,0",
        "n": 34,
        "lowChildren": 60045,
        "lowLinks": 64991,
        "highLinks": 1302636,
        "inside": 222,
        "excludedHF": 0,
        "Knext": 1464,
        "groups": 2990,
        "groupPairs": 3209,
        "maxWeight": 116,
        "maxGroup": 6,
        "maxDist": 9,
        "tail": "5041125114987",
        "minDiag": "-418648168460762",
        "minGersh": "-854699516306938",
        "badRows": 2
      },
      {
        "negative2": 576,
        "minor": {
          "i": 1,
          "j": 97,
          "d": "-1922852854258845679550909723275",
          "diag": [
            "-472622145987375",
            "4068470690796453"
          ],
          "off": "-1872294818680"
        },
        "maxTail": "645264014718336",
        "sh": "1,1,1",
        "n": 102,
        "lowChildren": 169709,
        "lowLinks": 193232,
        "highLinks": 3897912,
        "inside": 1102,
        "excludedHF": 0,
        "Knext": 4384,
        "groups": 8814,
        "groupPairs": 9851,
        "maxWeight": 128,
        "maxGroup": 6,
        "maxDist": 9,
        "tail": "5041125114987",
        "minDiag": "-472622145960563",
        "minGersh": "-1504503228870022",
        "badRows": 6
      },
      {
        "negative2": 1024,
        "minor": {
          "i": 6,
          "j": 86,
          "d": "-1581632914384879171728873272377",
          "diag": [
            "-384633824301258",
            "4102398932946044"
          ],
          "off": "60922278326095"
        },
        "maxTail": "675510765408258",
        "sh": "1,0,0",
        "n": 136,
        "lowChildren": 215662,
        "lowLinks": 257024,
        "highLinks": 5234568,
        "inside": 2280,
        "excludedHF": 0,
        "Knext": 5012,
        "groups": 11340,
        "groupPairs": 13532,
        "maxWeight": 134,
        "maxGroup": 3,
        "maxDist": 8,
        "tail": "5041125114987",
        "minDiag": "-384633824257520",
        "minGersh": "-3027922729723278",
        "badRows": 8
      }
    ],
    "refined": [
      {
        "negative2": 0,
        "minor": null,
        "maxTail": "120534594455889",
        "sh": "2,1,0",
        "n": 34,
        "lowChildren": 60045,
        "lowLinks": 64991,
        "highLinks": 1302636,
        "inside": 222,
        "excludedHF": 0,
        "Knext": 1464,
        "groups": 2990,
        "groupPairs": 3209,
        "maxWeight": 116,
        "maxGroup": 6,
        "maxDist": 9,
        "tail": "2348711793193",
        "minDiag": "5750559543062",
        "minGersh": "-390463597424335",
        "badRows": 2
      },
      {
        "negative2": 3,
        "minor": {
          "i": 1,
          "j": 3,
          "d": "-1146526050995781971849126302",
          "diag": [
            "2813420827657",
            "44332777833867"
          ],
          "off": "-35654632398911"
        },
        "maxTail": "137458549404002",
        "sh": "1,1,1",
        "n": 102,
        "lowChildren": 169709,
        "lowLinks": 193232,
        "highLinks": 3897912,
        "inside": 1102,
        "excludedHF": 0,
        "Knext": 4384,
        "groups": 8814,
        "groupPairs": 9851,
        "maxWeight": 128,
        "maxGroup": 6,
        "maxDist": 9,
        "tail": "2348711793193",
        "minDiag": "2813420854469",
        "minGersh": "-996697763555688",
        "badRows": 6
      },
      {
        "negative2": 0,
        "minor": null,
        "maxTail": "139082915255076",
        "sh": "1,0,0",
        "n": 136,
        "lowChildren": 215662,
        "lowLinks": 257024,
        "highLinks": 5234568,
        "inside": 2280,
        "excludedHF": 0,
        "Knext": 5012,
        "groups": 11340,
        "groupPairs": 13532,
        "maxWeight": 134,
        "maxGroup": 3,
        "maxDist": 8,
        "tail": "2348711793193",
        "minDiag": "135609076646011",
        "minGersh": "-2491494879570096",
        "badRows": 8
      }
    ]
  },
  "minor": [
    {
      "negative2": 3,
      "minor": {
        "i": 1,
        "j": 3,
        "d": "-1146526050995781971849126302",
        "diag": [
          "2813420827657",
          "44332777833867"
        ],
        "off": "-35654632398911"
      },
      "negatives": [
        {
          "i": 1,
          "j": 3,
          "d": "-1146526050995781971849126302",
          "diag": [
            "2813420827657",
            "44332777833867"
          ],
          "off": "-35654632398911"
        },
        {
          "i": 1,
          "j": 4,
          "d": "-891702547353226862134931482",
          "diag": [
            "2813420827657",
            "63964791190127"
          ],
          "off": "32736255484161"
        },
        {
          "i": 1,
          "j": 5,
          "d": "-1091292935730428430563732854",
          "diag": [
            "2813420827657",
            "63964791190131"
          ],
          "off": "35654632398911"
        }
      ],
      "maxTail": "137458549404002",
      "sh": "1,1,1",
      "n": 102,
      "lowChildren": 169709,
      "lowLinks": 193232,
      "highLinks": 3897912,
      "inside": 1102,
      "excludedHF": 0,
      "Knext": 4384,
      "groups": 8814,
      "groupPairs": 9851,
      "maxWeight": 128,
      "maxGroup": 6,
      "maxDist": 9,
      "tail": "2348711793193",
      "minDiag": "2813420854469",
      "minGersh": "-996697763555688",
      "badRows": 6
    }
  ]
}
```
## Reproduction code
```js
function constants(){
const S=10n**70n,F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>-F(-a,b);
function atan(n){let l=0n,u=0n;for(let i=0;i<100;i++){let d=(2n*BigInt(i)+1n)*BigInt(n)**BigInt(2*i+1),a=F(S,d),b=C(S,d);if(i%2){l-=b;u-=a}else{l+=a;u+=b}}// even term count yields underestimate; next positive term upper
 return [l,u+C(S,201n*BigInt(n)**201n)]}
let [a,b]=atan(5),[c,d]=atan(239),piL=16n*a-4n*d,piU=16n*b-4n*c;
function cb(x){let l=0n,u=10n*S;while(l+1n<u){let m=(l+u)/2n;if(m*m*m<=x)l=m;else u=m}return [l,u]}
let Llo=cb(F(56n*piL*S*S,3n))[0],Lhi=cb(C(56n*piU*S*S,3n))[1],D=10n**12n;
let kL=F(200n*piL*piL*D,Lhi*Lhi),kU=C(200n*piU*piU*D,Llo*Llo),
vL=F(10n*S*S*D,piU*Lhi),vU=C(10n*S*S*D,piL*Llo),selfL=F(-2837297480n*70n*S*D,1000000000n*Llo);
return {k:[String(kL),String(kU)],v:[String(vL),String(vU)],selfL:String(selfL)}
}

function shellCensus(){
const v=[],norm=x=>x.reduce((s,y)=>s+y*y,0);for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++)v.push([x,y,z]);
let byK=new Map;function comb(start,list,K){if(list.length===7){if(K>=6&&K<=8){let z=byK.get(K)||[];z.push(list.map(i=>v[i]));byK.set(K,z)}return}for(let i=start;i<=v.length-7+list.length;i++){let t=K+norm(v[i]);if(t<=8)comb(i+1,[...list,i],t)}}comb(0,[],0);
const mom=(a,b)=>[0,1,2].map(i=>a.reduce((s,p)=>s+p[i],0)+b.reduce((s,p)=>s+p[i],0)).join(',');
let byTotal={};for(let K=13;K<=14;K++){let map=new Map;for(let [j,A] of byK){let B=byK.get(K-j);if(!B)continue;for(let a of A)for(let b of B){let m=mom(a,b),d=map.get(m)||[];d.push([a,b]);map.set(m,d)}}byTotal[K]=map}
return {byK,byTotal}}
function verifyCubic(map){
const id=p=>p.map(q=>q.map(v=>v.join(',')).sort().join(';')).join('|'),absType=x=>x.split(',').map(Number).map(Math.abs).sort((a,b)=>b-a).join(',');
let sets=new Map([...map].map(([m,states])=>[m,new Set(states.map(id))])),types={};
for(let [m,states] of sets){let t=absType(m);if(!types[t])types[t]=[0,states.size];if(types[t][1]!==states.size)throw Error('sector type dim');types[t][0]++}
let maps=0;for(let x=0;x<3;x++)for(let y=0;y<3;y++)if(x!==y){let z=3-x-y;for(let sign=0;sign<8;sign++){let f=v=>[x,y,z].map((i,j)=>((sign>>j)&1?-1:1)*v[i]);for(let [m,states] of map){let t=sets.get(f(m.split(',').map(Number)).join(','));for(let ds of states){if(!t?.has(id(ds.map(sp=>sp.map(f)))))throw Error('cubic');maps++}}}}
return {types,maps,count:[...sets.values()].reduce((s,t)=>s+t.size,0),sectors:map.size}}
function directSchur(sectors,R=4,r=9n,E=10915705907407n,donor=20n,Lnum=-402003n,Lden=500000n,Kparent=14,reps=null,mixed=false,refined=false){
const B=2*R+1,N=B**3,F=(n,d)=>n/d-(n<0n&&n%d?1n:0n),C=(n,d)=>-F(-n,d),abs=n=>n<0n?-n:n,Sn=10n**12n,T=mixed?1000n:10n**6n,S=Sn*T,k=F(130773167904650n,r*r),vl=F(819303063920n,r),vu=C(819303063925n,r),self=F(-51120767329625n,r),a=F((donor-r)*k,donor),b=F(donor*Lnum*Sn,r*Lden),dK=K=>a*BigInt(K)+b-E;
const norm=x=>x.reduce((s,y)=>s+y*y,0),sum=(x,y)=>x.map((v,i)=>v+y[i]),sub=(x,y)=>x.map((v,i)=>v-y[i]),pk=x=>x.join(',');
const orbs=[];for(let s=0;s<2;s++)for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){let p=[x,y,z];orbs.push({s,p,K:norm(p),hi:Math.max(...p.map(Math.abs))>1, id:orbs.length})}
const decode=(v,s)=>s*N+(v[0]+R)*B*B+(v[1]+R)*B+v[2]+R;
const gcd=(x,y)=>{x=Math.abs(x);y=Math.abs(y);while(y){let t=x%y;x=y;y=t}return x},pack=v=>String.fromCharCode(...v);
let Pcache=new Map,Kcache=new Map;
function outputs(p,q){
 let idx=p*orbs.length+q;if(Pcache.has(idx))return Pcache.get(idx);let p0=orbs[p],q0=orbs[q],total=sum(p0.p,q0.p),map=new Map;
 for(let u=p0.s*N;u<(p0.s+1)*N;u++){
   let v0=sub(total,orbs[u].p);if(v0.some(x=>Math.abs(x)>R))continue;let v=decode(v0,q0.s);if(u===v||u===p||u===q||v===p||v===q)continue;
   let d=norm(sub(orbs[u].p,p0.p));if(!d)throw Error('zero direct');
   let i=Math.min(u,v),j=Math.max(u,v),sg=u<v?1:-1,ky=i*orbs.length+j,rec=map.get(ky);
   if(!rec){rec={i,j,num:0,den:1,hi:orbs[i].hi&&orbs[j].hi};map.set(ky,rec)}
   let n=rec.num*d+sg*rec.den,D=rec.den*d,g=gcd(n,D);rec.num=n/g;rec.den=D/g;
 }
 for(let [key,x] of map)if(!x.num)map.delete(key);
 Pcache.set(idx,map);return map
}
function kernel(u,v,p,q,sp){
 let x=u*orbs.length+v,y=p*orbs.length+q,ky=sp+':'+Math.min(x,y)+':'+Math.max(x,y);if(Kcache.has(ky))return Kcache.get(ky);
 if(orbs[u].s!==orbs[p].s||orbs[v].s!==orbs[q].s||pk(sum(orbs[u].p,orbs[v].p))!==pk(sum(orbs[p].p,orbs[q].p)))throw Error('incompatible');
 let lo=0n,hi=0n,count=0;let A=outputs(u,v),B=outputs(p,q);
 for(let [key,x] of A){if(!x.hi)continue;let y=B.get(key);if(!y)continue;let K=sp+orbs[x.i].K+orbs[x.j].K,D=dK(K)*BigInt(x.den*y.den);if(K<Kparent+2||D<=0n||K%2!==Kparent%2)throw Error('Q high');let N=vu*vu*T*BigInt(x.num*y.num);lo+=F(N,D);hi+=C(N,D);count++}
 let v0={lo,hi,count};Kcache.set(ky,v0);return v0
}
function getTail(Kp,cc){let out=0n;for(let m=BigInt(R);m<=64n;m++){let K=BigInt(Kp)+2n*m*m-BigInt(cc)*m;if(K<BigInt(Kparent+2))K=BigInt(Kparent+2);let D=dK(K);if(D<=0n)throw Error('tail');out+=C(vu*vu*(24n*m*m+2n)*T,m**4n*D)}if(2n*dK(BigInt(Kp)+2n*65n*65n-BigInt(cc)*65n)<a*65n*65n)throw Error('tailguard');return out+C(vu*vu*52n*T,3n*a*64n**3n)}
let tail=getTail(Kparent,mixed&&!refined?7:6),tc=new Map;function pt(k,dist){let c=0;while(c*c<4*dist)c++;let p=k+':'+c;if(!tc.has(p))tc.set(p,getTail(k,c));return tc.get(p)}
if(!reps)reps=[...sectors.keys()].filter(m=>m===m.split(',').map(Number).map(Math.abs).sort((a,b)=>b-a).join(','));
let results=[];
for(let sh of reps){
 let parents=sectors.get(sh).map(ds=>ds.flatMap((v,s)=>v.map(p=>decode(p,s))).sort((a,b)=>b-a)),n=parents.length,pi=new Map(parents.map((P,i)=>[pack(P),i])),groups=new Map,children=new Map,H=Array.from({length:n},()=>Array(n).fill(null)),GL=Array.from({length:n},()=>Array(n).fill(0n)),GU=Array.from({length:n},()=>Array(n).fill(0n)),diag=[],weights=Array(n).fill(0),wTail=Array(n).fill(0n),inside=0,excludedHF=0,lowLinks=0,highLinks=0,Knext=0,maxDist=0,groupPairs=0;
 for(let i=0;i<n;i++){
  let P=parents[i],occ=new Set(P),Kp=P.reduce((a,p)=>a+orbs[p].K,0),d=BigInt(Kp)*k*T+self*T;
  if((Kp!==Kparent&&(!mixed||Kp!==15))||pk(P.reduce((a,p)=>sum(a,orbs[p].p),[0,0,0]))!==sh)throw Error('rank');
  for(let j=0;j<14;j++)for(let l=j+1;l<14;l++){
    let u=P[l],v=P[j],ss=P.filter((_,k)=>k!==j&&k!==l),sg=((l+j)%2===0?-1:1)*-1; // descending p then q removal: p index l; q index j; product (-1)^(l+j). 
    // sign for descending representation with canonical c<e insertion via e then c: actual remove parity = (-1)^(l+j); store explicit.
    sg=((l+j)%2===0?1:-1);
    let g=pack(ss),G=groups.get(g)||[];G.push({i,u,v,sg,Kp,sp:Kp-orbs[u].K-orbs[v].K});groups.set(g,G);
    let dst=norm(sub(orbs[u].p,orbs[v].p));maxDist=Math.max(maxDist,dst);
    if(orbs[u].s===orbs[v].s)d-=C(vu*T,BigInt(dst));
    for(const rec of outputs(u,v).values()){
      if(rec.hi)continue;let {i:c,j:e,num,den}=rec;if(occ.has(c)||occ.has(e))continue;
      let child=ss.slice(),s1=sg;for(let x of [e,c]){let at=child.findIndex(y=>y<x);if(at<0)at=child.length;if(at%2)s1=-s1;child.splice(at,0,x)}
      num*=s1;let key=pack(child),ji=pi.get(key);
      if(ji!==undefined){if(H[i][ji])throw Error('duplicate H');H[i][ji]=[num,den];inside++;continue}
      let K=Kp-orbs[u].K-orbs[v].K+orbs[c].K+orbs[e].K;
      if(K===12){if(sh!=='0,0,0'||Kparent!==14)throw Error('unexpected HF');excludedHF++;continue}
      if(K<Kparent+2||K%2!==Kparent%2)throw Error('Q low');
      let ent=children.get(key)||{K,V:[]};if(ent.K!==K||ent.V.some(x=>x[0]===i))throw Error('duplicate finite');ent.V.push([i,num,den]);children.set(key,ent);lowLinks++;if(K===Kparent+2)Knext++;
    }
  }diag.push(d)
 }
 for(let group of groups.values()){
  for(let x of group){weights[x.i]+=group.length;wTail[x.i]+=BigInt(group.length)*(refined?pt(x.Kp,norm(sub(orbs[x.u].p,orbs[x.v].p))):tail)}
  for(let z=0;z<group.length;z++)for(let w=z;w<group.length;w++){let A=group[z],B=group[w],v=kernel(A.u,A.v,B.u,B.v,A.sp),sg=A.sg*B.sg,lo=sg===1?v.lo:-v.hi,hi=sg===1?v.hi:-v.lo;GL[A.i][B.i]+=lo;GU[A.i][B.i]+=hi;if(z!==w){GL[B.i][A.i]+=lo;GU[B.i][A.i]+=hi}else highLinks+=v.count;groupPairs++}
 }
 for(let {K,V} of children.values())for(let [i,b,bd] of V)for(let [j,c,cd] of V){let N=vu*vu*T*BigInt(b*c),D=dK(K)*BigInt(bd*cd);GL[i][j]+=F(N,D);GU[i][j]+=C(N,D)}
 let minG=null,minD=null,badRows=0,matrix=Array.from({length:n},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++){let d=diag[i]-E*T-GU[i][i]-wTail[i],g=d,rad=0n;if(minD===null||d<minD)minD=d;for(let j=0;j<n;j++){if(i===j)continue;let [x,y]=H[i][j]||[0,1],[z,w]=H[j][i]||[0,1];if(x*w!==z*y||GL[i][j]!==GL[j][i]||GU[i][j]!==GU[j][i])throw Error('Hermitian');let l=F(BigInt(x)*(x<0?vu:vl)*T,BigInt(y))-GU[i][j],u=C(BigInt(x)*(x<0?vl:vu)*T,BigInt(y))-GL[i][j];g-=abs(l)>abs(u)?abs(l):abs(u);let m=F(l+u,2n);matrix[i][j]=m;rad+=abs(l-m)>abs(u-m)?abs(l-m):abs(u-m)}matrix[i][i]=d-rad;if(g<=0n)badRows++;if(minG===null||g<minG)minG=g}
 let negatives=[],negative2=0,minor=null;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let d=matrix[i][i]*matrix[j][j]-matrix[i][j]*matrix[i][j];if(d<0n){negative2++;negatives.push({i,j,d:String(d),diag:[String(matrix[i][i]),String(matrix[j][j])],off:String(matrix[i][j])});if(!minor||d<BigInt(minor.d))minor={i,j,d:String(d),diag:[String(matrix[i][i]),String(matrix[j][j])],off:String(matrix[i][j])}}}
 results.push({negative2,minor,negatives,maxTail:String(wTail.reduce((x,y)=>x>y?x:y,0n)),sh,n,lowChildren:children.size,lowLinks,highLinks,inside,excludedHF,Knext,groups:groups.size,groupPairs,maxWeight:Math.max(...weights),maxGroup:Math.max(...[...groups.values()].map(x=>x.length)),maxDist,tail:String(tail),minDiag:String(minD),minGersh:String(minG),badRows})
}
return results
}function augmented(map){
 const R=1,N=27,v=[],norm=x=>x.reduce((s,y)=>s+y*y,0);for(let s=0;s<2;s++)for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++)v.push({s,p:[x,y,z],K:x*x+y*y+z*z});
 const enc=(p,s)=>s*N+(p[0]+1)*9+(p[1]+1)*3+p[2]+1,pack=p=>String.fromCharCode(...p),decode=p=>[p.filter(x=>v[x].s===0).map(x=>v[x].p),p.filter(x=>v[x].s===1).map(x=>v[x].p)],gcd=(a,b)=>{a=a<0n?-a:a;while(b){let t=a%b;a=b;b=t}return a},Q=(a,b)=>{let aa=BigInt(a),bb=BigInt(b),g=gcd(aa,bb);return[aa/g,bb/g]},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),out=new Map,receipt=[];
 for(let type of ['2,1,0','1,1,1','1,0,0']){
 const old=map.get(type),parents=old.map(ds=>ds.flatMap((v,s)=>v.map(p=>enc(p,s))).sort((a,b)=>a-b)),scores=new Map;
 for(let P of parents){let occ=new Set(P);for(let i=0;i<14;i++)for(let j=i+1;j<14;j++){let p=P[i],q=P[j],total=v[p].p.map((x,k)=>x+v[q].p[k]),chMap=new Map;
 for(let u=v[p].s*N;u<(v[p].s+1)*N;u++){let w=total.map((x,k)=>x-v[u].p[k]);if(w.some(x=>Math.abs(x)>1))continue;let z=enc(w,v[q].s);if(u===z||occ.has(u)||occ.has(z)||13-v[p].K-v[q].K+v[u].K+v[z].K!==15)continue;
 let D=norm(v[u].p.map((x,k)=>x-v[p].p[k]));if(!D)throw Error('zero');let c=P.filter((_,k)=>k!==i&&k!==j).concat([u,z]).sort((a,b)=>a-b),key=pack(c),term=Q(u<z?1:-1,D),e=chMap.get(key);chMap.set(key,{child:c,q:e?add(e.q,term):term})}
 for(let [key,e] of chMap){let t=Q(e.q[0]**2n,e.q[1]**2n);if(!t[0])continue;let r=scores.get(key);scores.set(key,{child:e.child,q:r?add(r.q,t):t})}
 }}
 let sorted=[...scores.entries()].sort((a,b)=>{let z=b[1].q[0]*a[1].q[1]-a[1].q[0]*b[1].q[1];return z<0n?-1:z>0n?1:a[0]<b[0]?-1:1}),pick=sorted.slice(0,16*parents.length);receipt.push({type,avail:sorted.length,N:pick.length,boundary:[pick.at(-1)[1].q.map(String),sorted[pick.length][1].q.map(String)]});out.set(type,old.concat(pick.map(x=>decode(x[1].child))))
 }
 return {out,receipt}}

const census=shellCensus(); console.log(constants(),verifyCubic(census.byTotal[14]),verifyCubic(census.byTotal[13])); console.log(directSchur(census.byTotal[14]),directSchur(census.byTotal[14],4,10n,8063464342292n)); for(const [s,l,d] of [[20n,-402003n,500000n],[30n,-794801n,500000n],[40n,-200963n,125000n]])console.log(directSchur(census.byTotal[13],4,9n,10915705907407n,s,l,d,13));let sel=augmented(census.byTotal[13]);console.log(sel.receipt,directSchur(sel.out,4,9n,10915705907407n,30n,-794801n,500000n,13,null,true,false),directSchur(sel.out,4,9n,10915705907407n,30n,-794801n,500000n,13,null,true,true));
```
