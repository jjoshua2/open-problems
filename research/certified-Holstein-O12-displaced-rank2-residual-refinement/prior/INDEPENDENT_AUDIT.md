# Independent FULL PASS: O12 four-electron Holstein coherent-residual trial and spin identity (2026-12-27)

Author note /agent_notes/o12_coherent_residual_spin_20261227.md and exact coherent q chunks/replay. Hosted JS, no VM/GPU. Independent fresh source official quantum-many-body-leaderboard/quantum-many-body-leaderboard pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16 and main match raw SHA 7fdfe02a257a455c948356521a94597d23d79205. Actual 12 open chain, spinful 2+2, t=ω=g=1, source unshifted +n(a+a†), zero-point omitted, U=0. Source journal corroboration Table I DMRG −10.782 total t (no reported sigma), stronger than new exact trial upper by .116374611208; no nominal record or error estimate. Fresh active lower CSV 8b12cd106bac991a66b90c3c6e5af5c1b8adad79 row exact −119956975309/10000000000, prior independently audited full oscillator floor unchanged.

## Independent displaced coherent contraction
Set parity transformed oscillator b so H=−hopping+N−Σ n(b+b†). All frozen 4 coherent q chunks checked: each 2178 entries, positive BigInts, 4356 entries per profile. Construct electronic Fock words by explicit combined 24-bit rank and literal CAR sign for annihilation then creation for both directions, no assumed no-sign rule; 4356 configurations, 29040 directed hops, all signs +1 for hopping matrix element, H hopping −1. Profiles α=(537,169,49,13)/1000 and β=(850,90,20,0)/1000 convolved with literal open densities. Independent displaced creation form:
u=[C_u+P_u·(b†−α)]|α>, with C=a+b(α²−2n·α), P=b(α−n) for own contribution of aψ+bHψ. Incoming Hψ from neighboring electronic source −b|α_y> with zero P; external q weights kept separate. This differs from author's unshifted creator polynomial. All coherent vectors and finite-degree creator polynomials lie in the number-operator domain; finite electronic sums, linear interaction relatively number bounded, so Hψ trial is valid and its form expectation includes exact all terms. No Fock cutoff.

For each pair, S=exp(−||α−β||²/2), A=C_u+P_u·(β−α), B=C_v+P_v·(α−β). Canonical commutation gives <u|v>/S=AB+P_u·P_v=F. Direct lowering b_i u=α_i u+P_ui |α>, b_i v=β_i v+P_vi |β>, so <u|N|v>=Σ<b_i u|b_i v>. Source from the two corresponding adjoints, giving (<u|H_x|v>/S)=(α·β−n·(α+β))F+[P_u·(β−n)]B+[P_v·(α−n)]A+P_u·P_v. Direct finite coefficient polynomial, not formal H^3 or approximate residual. Independent code scales own C by D², P by D, evaluates all shifted differences, accumulates both norm and H at D^4,D^6 respectively and q weights. Reverse ordering and neighbor traversal from author's code; all counts match. Three controls one profile, one profile residual, two profile residual respectively 18876/1060356/4208028 pairs = 5287260 total. Aggregate by integer exponent e, compute e^(−e/(2D²)) via alternating 33/32 polynomial on e/(32D²) then four outward-directed squarings at 1e50. Bound polynomial by Taylor remainder with correct alternating signs for all nonnegative arguments, no convergence approximation; lower positivity checked before squaring. All 6 author raw norm/ham 1e35 enclosures contain independently calculated 1e50 intervals; all 3 outward energy intervals, counts and maximum exponent agree. Negative H and positive N sign-specific ratio check. Selected U−10.665625388792, separate controls −10.389516823776 and −10.573946933208, certified gains at least .276108565015 and .091678455583 using conservative endpoint subtraction; author's .276108565016/.091678455584 as written are differences of rounded upper endpoints, not interval-certified true Rayleigh gains (off by one tick). Material .01 gate still passes overwhelmingly. Full interval [−11.9956975309,−10.665625388792], width 1.330072142108.

## Spin identity, positivity and exact sector exclusion
Full Hilbert fixed 2+2 electrons and 12 oscillator modes. Linear source relative form bound to N gives H≥εN−Cε for any 0<ε<1 using completed square or Cauchy; finite-rank number subspaces hence compact form embedding and compact resolvent. Finite oscillator support and finite electronic basis form core. Parity gauge makes source offdiagonal negative and open spin-major nearest-neighbor CAR makes hopping nonpositive. Connected full countable graph: each fixed-number same-spin exclusion chain connected (slide particles through vacancies to target positions); all electronic configurations connected independently for spins. At any site move an electron there without changing oscillator occupations, then raise/lower oscillator as needed and move back. Thus paths connect arbitrary number configurations. On finite cutoff containing a finite path, e^(−tH_cut) entry strictly positive from diagonal interaction picture/Dyson path with positive factors. Larger cutoffs retain all path contributions, nonnegative new terms, so uniform positive lower for that entry; form core Galerkin convergence yields full positivity improving semigroup. Compact bottom simple, strictly positive. Doubly occupied distinct two-site Slater determinant with all other sites empty and oscillator vacuum is spin singlet (S^+ and S^− annihilate because each occupied spin pair has both), choose coefficient +1 in spin-major basis. Strictly positive overlap with ground. H spin-independent and SU2 commutes; ground unique in Mz=0 implies an S² eigenvector, positive singlet overlap means S=0. All total integer S multiplets for fixed Ne=4 contain Mz=0, hence global fixed-N ground unique and singlet. Compact resolvent yields qualitative positive full spectral gap but no certified quantitative first spectral gap. No periodic sign transfer or bulk/phase claim.

Complete square in any electronic configuration: N−n·(b+b†)=Σ(b_i−n_i)†(b_i−n_i)−Σn_i², so H≥T−4−2D_double. H spin-invariant, each S≥m multiplet includes Mz=m. Alternate sorted tuple delete/insert representation independently checks all 2640/495 electronic states and 8360/1320 undirected hoppings for 3+1/4+0, no CAR sign discrepancy. Rerun author numerical proposal to recover q, then independently verify exact positive ratios and complete Rayleigh sums: every published floor and exact numerator/denominator matches. For Z matrix with q>0, conjugate by diag(q) and use row diagonal dominance to establish H_e−L PSD (equivalently graph Laplacian plus positive row reserve). Separate alternative power proposal shift14, 3500 iterations, 1e13 integer rounding, exact row checking gives stronger 3+1 floor −11.947997139337 and 4+0 floor −10.345946678323. Stronger independent S2 excitation separation ≥.319678710469 vs original .319678637319. Both rigorous, retain original author control. For S≥1 the 3+1 electronic square comparator trial exact Rayleigh below selected U, so even exact comparator minimum cannot supply quantitative S≥1 gap above U; not actual spin-1 non-gap or ground-spin uncertainty. Note ground identity independent of quantitative S2. No inferred order among excited S sectors.

## Temple scalar comparison nonwin
Define old parity-gauge b=new c+1/3. Then N−n(b+b†)=Σ c†c−Σ(n−1/3)(c+c†)−4/3, using fixed N=4 and L=12; uniform shifted oscillator decoupled. Σ(n−1/3)²=Σn²−4/3≤8−4/3=20/3; rank r→r+1 source norm²≤(20/3)(r+1) by normalized collective mode identity per electronic configuration. Kinetic free actual T_min≤−50/7: normalized (1,2,3,3,2,1)/√28 orbital on each disjoint block of 6, each occupied by up and down. Each orbital kinetic −50/28, total −50/7. Optimistic scalar comparator kinetic −7 (higher than actual min) with rank r diagonal r−7−4/3 and offdiagonal −√(20(r+1)/3). Unit constant vector on r3..9, mean ranks6, sum square roots strictly >5+5+6+6+7+7=36, Rayleigh strictly below −7−4/3+6−72/7=−265/21. Thus scalar comparator cannot deliver a Temple pole above selected U even with optimistic kinetic, not general Temple impossibility. Removing entire phonon rank-zero deletes 4356 electronic dimensions, not a single direction, so no valid second-pole inference. No precision claim.

## Fresh receipts
[
  {
    "ref": "8f93cdc52874c5da118c520485f6ce9b5d2eda16",
    "sha": "7fdfe02a257a455c948356521a94597d23d79205",
    "source": {
      "model": "Holstein",
      "lattice": "chain",
      "n_sites": 12,
      "boundary": "O",
      "params": {
        "t": 1,
        "w": 1,
        "g": 1,
        "spinless": false,
        "N_up": 2,
        "N_dn": 2
      },
      "instance_id": "Holstein/chain_12_O_e4_w1_g1",
      "rows": [
        {
          "energy": -10.782,
          "sigma": null,
          "energy_variance": null,
          "dof": 4,
          "einf": null,
          "v_score": null,
          "method": "DMRG",
          "ansatz": null,
          "method_detail": "up to 2^5 − 1 = 31 phonons per site, up to 400 density-matrix eigenstates kept",
          "method_as_published": "DMRG, m = 400",
          "family": "tensor network",
          "bound_type": "variational",
          "bound_type_reason": "variational ansatz at a stated size; energy is an upper bound (assigned during source reading)",
          "reference": "Chakraborty, Tezuka & Min, Interacting-Holstein and extended-Holstein bipolarons, Phys. Rev. B 89, 035146 (2014), doi:10.1103/PhysRevB.89.035146, arXiv:1306.4751",
          "peer_reviewed": true,
          "source": "sweep-allresults-2026-11-16",
          "provenance": "primary",
          "verified": {
            "checked_on": "2026-11-16",
            "method": "source text of arXiv:1306.4751 read locally (arXiv HTML or pypdf layout text); value copied from the harvested cell and the text, no LLM transcription of numbers; first reading and an adversarial second reading (2026-11-16)",
            "reported_as": "−10.782",
            "note": "Table I, 12 sites, column E4 (DMRG) (line 118); version read: arXiv text (sources/1306.4751.txt); the journal version was not reached from this session, to be read on the verification pass (RULES.md 8) | Eq. (1), lines 46-56: H = -sum (t c+_i,s c_i+1,s + h.c.) + ω sum a+a + gω sum f_j(i) n_i,s (a+_j + a_j) + U sum n n; Holstein for f_j(i) = δ_ij and U = 0; λ = ω g^2 / (2t) for the Holstein case (Eq. 3, lines 71-75), so the coefficient of n_i(a+ + a) is G = gω with λ = G^2/(2tω); ω = 1, λ = 0.5 gives G = 1. Table I (lines 110-121): E4 in units of t, four electrons (2 up, 2 down, line 129); SC-VAED in periodic and DMRG in open boundaries (lines 130-132).",
            "secondary_of": null,
            "journal_read": {
              "checked_on": "2026-11-18",
              "scope": "value",
              "method": "arXiv:1306.4751v2 (qmbl sources/1306.4751.txt) and journal Phys. Rev. B 89, 035146 (2014), APS PDF (run sources/J-PhysRevB.89.035146.txt, pypdf layout)",
              "location": "Table I, 12 sites, column E4 (DMRG) (arXiv lines 118-121; journal p. 035146-2)",
              "reported_as": "−10.782 total, units of t, four electrons (2 up, 2 down), ω = 1.0, λ = 0.5",
              "conversion": "total, no shift: H has + gω Σ f_j(i) n_i,σ (a†_j + a_j) and ω Σ a†a without zero-point term; Holstein f_j(i) = δ_ij; λ = ωg²Σf²/(2t) = 0.5 at ω = 1 gives g = 1 and coefficient gω = 1 = instance g",
              "note": "Value, boundaries, filling and couplings agree; the journal prints the same digits as the arXiv text. Corrected on the same pass: method_detail (method_names.mjs).",
              "source_entry": "SP1-holstein#12 (qmbl-verify 2026-11-18)"
            }
          },
          "compute": {
            "parameters": null,
            "gpu_hours": null,
            "device": null,
            "n_devices": null,
            "samples": null,
            "wall_clock": null,
            "cpu_core_hours": null,
            "bond_dimension": 400,
            "iterations": null,
            "reported_as": "method string: \"DMRG, m = 400\"",
            "source": "the row's published method string (scripts/method_names.mjs, 2026-09-17)",
            "scope": "row",
            "confidence": "high",
            "note": "Only the numbers the method string states; nothing else about this run's cost is recorded."
          }
        }
      ]
    }
  },
  {
    "ref": "main",
    "sha": "7fdfe02a257a455c948356521a94597d23d79205",
    "source": {
      "model": "Holstein",
      "lattice": "chain",
      "n_sites": 12,
      "boundary": "O",
      "params": {
        "t": 1,
        "w": 1,
        "g": 1,
        "spinless": false,
        "N_up": 2,
        "N_dn": 2
      },
      "instance_id": "Holstein/chain_12_O_e4_w1_g1",
      "rows": [
        {
          "energy": -10.782,
          "sigma": null,
          "energy_variance": null,
          "dof": 4,
          "einf": null,
          "v_score": null,
          "method": "DMRG",
          "ansatz": null,
          "method_detail": "up to 2^5 − 1 = 31 phonons per site, up to 400 density-matrix eigenstates kept",
          "method_as_published": "DMRG, m = 400",
          "family": "tensor network",
          "bound_type": "variational",
          "bound_type_reason": "variational ansatz at a stated size; energy is an upper bound (assigned during source reading)",
          "reference": "Chakraborty, Tezuka & Min, Interacting-Holstein and extended-Holstein bipolarons, Phys. Rev. B 89, 035146 (2014), doi:10.1103/PhysRevB.89.035146, arXiv:1306.4751",
          "peer_reviewed": true,
          "source": "sweep-allresults-2026-11-16",
          "provenance": "primary",
          "verified": {
            "checked_on": "2026-11-16",
            "method": "source text of arXiv:1306.4751 read locally (arXiv HTML or pypdf layout text); value copied from the harvested cell and the text, no LLM transcription of numbers; first reading and an adversarial second reading (2026-11-16)",
            "reported_as": "−10.782",
            "note": "Table I, 12 sites, column E4 (DMRG) (line 118); version read: arXiv text (sources/1306.4751.txt); the journal version was not reached from this session, to be read on the verification pass (RULES.md 8) | Eq. (1), lines 46-56: H = -sum (t c+_i,s c_i+1,s + h.c.) + ω sum a+a + gω sum f_j(i) n_i,s (a+_j + a_j) + U sum n n; Holstein for f_j(i) = δ_ij and U = 0; λ = ω g^2 / (2t) for the Holstein case (Eq. 3, lines 71-75), so the coefficient of n_i(a+ + a) is G = gω with λ = G^2/(2tω); ω = 1, λ = 0.5 gives G = 1. Table I (lines 110-121): E4 in units of t, four electrons (2 up, 2 down, line 129); SC-VAED in periodic and DMRG in open boundaries (lines 130-132).",
            "secondary_of": null,
            "journal_read": {
              "checked_on": "2026-11-18",
              "scope": "value",
              "method": "arXiv:1306.4751v2 (qmbl sources/1306.4751.txt) and journal Phys. Rev. B 89, 035146 (2014), APS PDF (run sources/J-PhysRevB.89.035146.txt, pypdf layout)",
              "location": "Table I, 12 sites, column E4 (DMRG) (arXiv lines 118-121; journal p. 035146-2)",
              "reported_as": "−10.782 total, units of t, four electrons (2 up, 2 down), ω = 1.0, λ = 0.5",
              "conversion": "total, no shift: H has + gω Σ f_j(i) n_i,σ (a†_j + a_j) and ω Σ a†a without zero-point term; Holstein f_j(i) = δ_ij; λ = ωg²Σf²/(2t) = 0.5 at ω = 1 gives g = 1 and coefficient gω = 1 = instance g",
              "note": "Value, boundaries, filling and couplings agree; the journal prints the same digits as the arXiv text. Corrected on the same pass: method_detail (method_names.mjs).",
              "source_entry": "SP1-holstein#12 (qmbl-verify 2026-11-18)"
            }
          },
          "compute": {
            "parameters": null,
            "gpu_hours": null,
            "device": null,
            "n_devices": null,
            "samples": null,
            "wall_clock": null,
            "cpu_core_hours": null,
            "bond_dimension": 400,
            "iterations": null,
            "reported_as": "method string: \"DMRG, m = 400\"",
            "source": "the row's published method string (scripts/method_names.mjs, 2026-09-17)",
            "scope": "row",
            "confidence": "high",
            "note": "Only the numbers the method string states; nothing else about this run's cost is recorded."
          }
        }
      ]
    }
  }
]
Prior active exact row: ["8b12cd106bac991a66b90c3c6e5af5c1b8adad79",["Holstein/chain_12_O_e4_w1_g1,-119956975309/10000000000,-119956975309/10000000000,-11.9956975309,-11.9956975309,1,HOL-RELATIVE-OSCILLATOR-EDGE-SCHUR,\"ready; original full oscillator lower, independently audited capacity and infinite Jacobi Schur\",Actual O12 P6 AP8 Holstein full relative oscillator edge Schur lower transfers,7909,3,b239e5de4f9f13a1aaf8eaf15bb7db1df1045934,https://github.com/jjoshua2/open-problems/blob/a3542cb7422360576769858ee0031028941331d3/CERTIFIED_LOWER_BOUNDS.md#L7909"]]
Independent moment receipts:
[
  {
    "interval": [
      "-10389516823777",
      "-10389516823776"
    ],
    "groupCounts": [
      1,
      5
    ],
    "norm": [
      "10000000000462406994900000000000000000000000000000000000000000000000000000000000000",
      "10000000000462406994900000000000000000000000000000000000000000000000000000000000000"
    ],
    "ham": [
      "-103895168242569360238303804776330359098054679959067676403758973984952408000000000000000000",
      "-103895168242569360238303804776330359098054679959049420141484652977487280000000000000000000"
    ],
    "scale": "100000000000000000000000000000000000000000000000000",
    "pairs": 18876,
    "maxE": 302578,
    "edges": 14520,
    "maxComponents": 1
  },
  {
    "interval": [
      "-10573946933209",
      "-10573946933208"
    ],
    "groupCounts": [
      61,
      410
    ],
    "norm": [
      "10495214517063264528931170099928462422685049110082739930043673948811053823885529653657600000000",
      "10495214517063264528931170099928462422685049110096940557245243321082241896601080374067200000000"
    ],
    "ham": [
      "-110975841356062377694385834128258932094910935487617721445789943287614969701353230133196376268800000000",
      "-110975841356062377694385834128258932094910935487552974745117464791549814635352480751895257907200000000"
    ],
    "scale": "100000000000000000000000000000000000000000000000000",
    "pairs": 1060356,
    "maxE": 1747706,
    "edges": 14520,
    "maxComponents": 9
  },
  {
    "interval": [
      "-10665625388793",
      "-10665625388792"
    ],
    "groupCounts": [
      14238,
      36665
    ],
    "norm": [
      "10000025437381602760139971206628907948478690348210124608075729525184851099284724755435053158400",
      "10000025437381602760139971206628907948478690348222636960055157652171650048974976924825725593600"
    ],
    "ham": [
      "-106656525193510951945202141333836048405868593778340073473725752978316018657735285389339017971422208000",
      "-106656525193510951945202141333836048405868593778272074985579465899878902835766479788168754756313600000"
    ],
    "scale": "100000000000000000000000000000000000000000000000000",
    "pairs": 4208028,
    "maxE": 6133000,
    "edges": 14520,
    "maxComponents": 18
  }
]
Author raw containment and exact endpoint checks:
[
  {
    "i": 0,
    "interval": true,
    "norm": true,
    "ham": true,
    "groups": true,
    "pairs": true
  },
  {
    "i": 1,
    "interval": true,
    "norm": true,
    "ham": true,
    "groups": true,
    "pairs": true
  },
  {
    "i": 2,
    "interval": true,
    "norm": true,
    "ham": true,
    "groups": true,
    "pairs": true
  }
]
Independent spin comparisons (q frozen separately):
[
  {
    "a": {
      "k": 3,
      "N": 2640,
      "edges": 8360,
      "floor": "-11947998576544",
      "lo": "-30620044",
      "ld": "2562776",
      "rayleigh": [
        "-11947997082336287271415724",
        "1000000000000606240978202"
      ]
    },
    "b": {
      "k": 3,
      "N": 2640,
      "edges": 8360,
      "lo": "-30620044",
      "ld": "2562776",
      "floor": "-11947998576544",
      "rayleigh": [
        "-11947997082336287271415724",
        "1000000000000606240978202"
      ]
    },
    "c": {
      "k": 3,
      "N": 2640,
      "edges": 8360,
      "lo": "-560707271",
      "ld": "46928976",
      "floor": "-11947997139337",
      "rayleigh": [
        "-1194799708232965326248259136",
        "100000000000005100072420654"
      ]
    }
  },
  {
    "a": {
      "k": 4,
      "N": 495,
      "edges": 1320,
      "floor": "-10345946751473",
      "lo": "-362678498",
      "ld": "35055129",
      "rayleigh": [
        "-10345946675981592558018032",
        "1000000000001793447249623"
      ]
    },
    "b": {
      "k": 4,
      "N": 495,
      "edges": 1320,
      "lo": "-362678498",
      "ld": "35055129",
      "floor": "-10345946751473",
      "rayleigh": [
        "-10345946675981592558018032",
        "1000000000001793447249623"
      ]
    },
    "c": {
      "k": 4,
      "N": 495,
      "edges": 1320,
      "lo": "-13010467330",
      "ld": "1257542469",
      "floor": "-10345946678323",
      "rayleigh": [
        "-1034594667596313502402869008",
        "100000000000000941195853317"
      ]
    }
  }
]
