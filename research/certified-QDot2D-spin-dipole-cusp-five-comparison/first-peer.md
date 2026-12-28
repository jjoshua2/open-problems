# Independent PASS: five actual planar two-electron QDot first excitation identities (2026-12-27)

Independent reviewer. Read immutable author blobs in jjoshua2/open-problems: {"readme":"ff0c54ba6ee90debe9f29a5ca398ea6d9081a61f","code":"df5ca9986fc980c5187d0d873f9036b4cb9afa6b","inputs":"3e3fb5b75e1cb9d0626ca9d5c85a43d6799a716d","rows":"beae270bc33c6a82ec6938909022f6d0e4c03d98","source":"aa89db79d3b826641737aef111c42c5a1fcf07b7"}. No external writes, registry changes, VM, GPU, or benchmark used. All 10 fresh connector reads from official quantum-many-body-leaderboard/quantum-many-body-leaderboard at 8f93cdc52874c5da118c520485f6ce9b5d2eda16 and main matched the five claimed hashes. Explicit fixed opposite spin 1+1, open harmonic planar, total Hartree, literal omega values .1,.28,.5,1,.01; no approximation of rational aliases. Source receipts below. Exact active lower ledger blob 8b12cd106bac991a66b90c3c6e5af5c1b8adad79 checked, all five rationals match. Dedicated upper ledger 1e48dea21dcfac77349114f22a82578e631bef4c checked for .1,.28,.01, all exact match. Inherited .5 and1 reference peer manifest 3f1f30c3c7ef6c5341aa6c059b91369f21678aa2 and its independent report df6000ce476a77b73891dad6b0018c1355363c8b confirm exact prior intervals [1.659772149994297,1.659772149994302] and [3,3], respectively. Also fetched prior archive reconciliation 9b10c22ce68fec883124695fbdebac64c1f8845e and independent entropy report 1dfd4c7055a64b4b0753793fabc07927c76cb88a; these are inherited audited ground anchors, not newly solved energies.

## Independent continuum proof

The source Hamiltonian H=sum_i[-Δ_i/2+ω²r_i²/2]+1/|r1-r2|, no magnetic field, separates under R=(r1+r2)/2 and r=r1−r2, Jacobian modulus 1, kinetic −Δ_R/4−Δ_r, trap ω²R²+ω²r²/4. COM mass2 oscillator unique ground ω, next level at 2ω. The full fixed N_up=N_dn=1 sector is isomorphic to ordinary spatial L² of two distinguishable coordinates via ordered creation; even relative parity belongs to the spin singlet, odd parity to the S=1, M_S=0 component of the triplet under full fermionic antisymmetry. Fourier sectors with integer angular m under relative inversion have parity (−1)^m. Exchange leaves COM intact. After x=√ω r, relative units ω, h_m=−∂²−(1/x)∂+m²/x²+x²/4+λ/x, λ=1/√ω.

The harmonic confinement plus nonnegative Coulomb form yields compact resolvent (local Rellich and uniform control of mass tails); hence actual minimizing normalized eigenstates in all angular sectors. Radial m=0 and |m|=1 are simple by positivity of the Friedrichs radial semigroup or one-dimensional Sturm oscillation on connected radial domain. For any nonzero m the normalized minimizer is itself an admissible m=0 radial function with strictly lower expectation after subtracting m²/x². Likewise |m|≥2 compared to |m|=1 by inclusion and strict subtraction of (m²−1)/x²; centrifugal expectations finite for nonzero m, strictly positive. This proves ground m=0/COM0 unique and excludes all |m|≥2 from the first excitation without evaluating their numerical energies. Radial higher |m|=1 excluded by the checked second-pole strict inequality; higher m=0 by its first-radial pole. Any excited COM with any relative state is ≥ ground+ω. All sectors exhausted, no accidental additional angular or COM degeneracy at the first excited energy. In full two-electron spin space first excited eigenstate space has dimension 2×3=6 (m=±1, triplet spin components); in actual fixed population M_S=0 it has dimension 2, not six distinct eigenvalues. Spatial total Lz=±1, COM ground. This is exact zero-field finite-system excitation identity and gap, not a phase, thermal statement, or spectroscopy/selection-rule claim.

The tangent inequality follows convexity of y↦λy^(−1/2), y=x², at x0²: λ/x≥3λ/(2x0)−λx²/(2x0³). Checked c=1/4−λ/(2x0³)>0. The isotropic 2D oscillator −Δ+c x² radial energies 2√c(2n+|m|+1), via Laguerre radial eigenfunctions x^|m|e^(−√c x²/2)L_n^|m|(√c x²). Form minmax in full radial sectors (no finite-basis lower assumption) proves B0=6√c+shift ≤ first excited radial m0; B1=8√c+shift ≤ first excited radial m1. All Etrial<B1. Temple is valid for h1: variance=||h1ψ||²/||ψ||²−Etrial²; by spectral decomposition Etrial−Eground ≤ variance/(B1−Etrial) when Etrial<B1. Direct operator domain: x e^{±iφ} is x_cart±iy_cart, Gaussian smooth, Laplacian finite; Coulomb times this trial bounded near point, locally L² with no delta, at infinity exponential decay. Weak action equals the L² vector by integration by parts on smooth compact support and form density. No questionable H² pointwise domain needed.

Independent gradient matrix for φ_a=x exp(−a x²): T_ab=2I0−2(a+b)I2+4ab I4, using radial derivative product plus m²/x². Potential λI1+I4/4. Independent closed moments I_(2j)=j!/(2s^(j+1)), I_(2j−1)=(2j−1)!! sqrt(π/s)/(2^(j+1)s^j), s=a+b, j≥1. Direct differentiation yields h1 φ_a=e^(−a x²)[λ+8ax+(1/4−4a²)x³]. Residual norm paired with all powers k+l, not a formal Laplacian squared. Used ALL ordered 20×20 pairs each, 2,000 pairs overall, separate from author's triangular contraction. At fixed 1e105 scale with directed signed interval division and independently bisection integer sqrt verified by adjacent-square tests, pi via π=4(atan(1/2)+atan(1/3)), each 180-term alternating arctan plus next omitted positive term (since partial even term count); tan sum=1 giving angle π/4. This independent pi avoids author's Machin formula and independent moment factorial avoids recurrence. All 20 raw author 1e70 N,H,H2,π enclosures contain independent 1e105 intervals; all five independent gradient/operator H enclosures overlap; all 105 published outward endpoint fields at 1e15 exact match. Positive norm, c, variance, denominator and material gates checked directly. Virial control: relative normalized m1 ground scale derivative 2T−2Vtrap+Vc=0 gives E=2Vtrap+Vc/2≥<x²>/2; lower E1−E0≥<x^−2>≥1/<x²>≥1/(2 Urel1). All Temple gap endpoints dominate this exact fallback. Dropping Coulomb, first radial m0 + COM pole 4ω; fails gate for .1,.28,.01, passes .5,1. These are scoped nonwins of that free comparison, not true energy or phase exclusions.

All q safe integer, max abs q=1e12 and all common 20 unique exponents on stated grid; tangent i/40 values i=108,104,103,101,126, all in predeclared range. .01 listed last as heldout. I verify frozen inputs/controls; author reports predeclaration before screening, not independently time-stamped by this replay. No reliance on numeric optimization outputs or grid selection optimality for theorem. All ten strict margins exceed .0001 total Hartree, .01 weakest radial margin .000341342652274. No new ground energy, no variational leaderboard claim, no higher-spectrum completeness beyond first excitation identity.

## Fresh source receipts
[
  {
    "w": "0.1",
    "ref": "8f93cdc52874c5da118c520485f6ce9b5d2eda16",
    "sha": "bb4dbb602299340aaaabd928f282e507b51bad74",
    "header": {
      "model": "QDot2D",
      "lattice": "harmonic",
      "params": {
        "omega": 0.1,
        "N_up": 1,
        "N_dn": 1
      },
      "n_sites": 2,
      "boundary": "O",
      "instance_id": "QDot2D/harmonic_2_O_1_1_w0.1"
    },
    "sourceNote": "Table I, row N = 2, ω = 0.1, column RBM; sources/2210.00365.txt line 895; version read: arXiv text (sources/2210.00365.txt); journal version read 2026-11-28 (publisher PDF), the same digits: Front. Phys. 11, 1061580 (2023), Table 2 | Eq. (4): H = 1/2 sum_i [ -nabla_i^2 + ω^2 r_i^2 + sum_{j≠i} 1/r_ij ] (the bracket encloses the pair sum, PDF p. 3), the instance's Hamiltonian; 'natural units' (ref. [15]); Table I caption: 'The energy is given in Hartree units, and the numbers in parenthesis are the statistical uncertainties in the last digit'; total energies, no conversion."
  },
  {
    "w": "0.1",
    "ref": "main",
    "sha": "bb4dbb602299340aaaabd928f282e507b51bad74",
    "header": {
      "model": "QDot2D",
      "lattice": "harmonic",
      "params": {
        "omega": 0.1,
        "N_up": 1,
        "N_dn": 1
      },
      "n_sites": 2,
      "boundary": "O",
      "instance_id": "QDot2D/harmonic_2_O_1_1_w0.1"
    },
    "sourceNote": "Table I, row N = 2, ω = 0.1, column RBM; sources/2210.00365.txt line 895; version read: arXiv text (sources/2210.00365.txt); journal version read 2026-11-28 (publisher PDF), the same digits: Front. Phys. 11, 1061580 (2023), Table 2 | Eq. (4): H = 1/2 sum_i [ -nabla_i^2 + ω^2 r_i^2 + sum_{j≠i} 1/r_ij ] (the bracket encloses the pair sum, PDF p. 3), the instance's Hamiltonian; 'natural units' (ref. [15]); Table I caption: 'The energy is given in Hartree units, and the numbers in parenthesis are the statistical uncertainties in the last digit'; total energies, no conversion."
  },
  {
    "w": "0.28",
    "ref": "8f93cdc52874c5da118c520485f6ce9b5d2eda16",
    "sha": "fd595227c84392fd11e815d22a3b1c53adf329d2",
    "header": {
      "model": "QDot2D",
      "lattice": "harmonic",
      "params": {
        "omega": 0.28,
        "N_up": 1,
        "N_dn": 1
      },
      "n_sites": 2,
      "boundary": "O",
      "instance_id": "QDot2D/harmonic_2_O_1_1_w0.28"
    },
    "sourceNote": "Table I, row N = 2, ω = 0.28, column RBM; sources/2210.00365.txt line 897; version read: arXiv text (sources/2210.00365.txt); journal version read 2026-11-28 (publisher PDF), the same digits: Front. Phys. 11, 1061580 (2023), Table 2 | Eq. (4): H = 1/2 sum_i [ -nabla_i^2 + ω^2 r_i^2 + sum_{j≠i} 1/r_ij ] (the bracket encloses the pair sum, PDF p. 3), the instance's Hamiltonian; 'natural units' (ref. [15]); Table I caption: 'The energy is given in Hartree units, and the numbers in parenthesis are the statistical uncertainties in the last digit'; total energies, no conversion."
  },
  {
    "w": "0.28",
    "ref": "main",
    "sha": "fd595227c84392fd11e815d22a3b1c53adf329d2",
    "header": {
      "model": "QDot2D",
      "lattice": "harmonic",
      "params": {
        "omega": 0.28,
        "N_up": 1,
        "N_dn": 1
      },
      "n_sites": 2,
      "boundary": "O",
      "instance_id": "QDot2D/harmonic_2_O_1_1_w0.28"
    },
    "sourceNote": "Table I, row N = 2, ω = 0.28, column RBM; sources/2210.00365.txt line 897; version read: arXiv text (sources/2210.00365.txt); journal version read 2026-11-28 (publisher PDF), the same digits: Front. Phys. 11, 1061580 (2023), Table 2 | Eq. (4): H = 1/2 sum_i [ -nabla_i^2 + ω^2 r_i^2 + sum_{j≠i} 1/r_ij ] (the bracket encloses the pair sum, PDF p. 3), the instance's Hamiltonian; 'natural units' (ref. [15]); Table I caption: 'The energy is given in Hartree units, and the numbers in parenthesis are the statistical uncertainties in the last digit'; total energies, no conversion."
  },
  {
    "w": "0.5",
    "ref": "8f93cdc52874c5da118c520485f6ce9b5d2eda16",
    "sha": "e6230402955a609cb19550636f356a923b7fabc0",
    "header": {
      "model": "QDot2D",
      "lattice": "harmonic",
      "params": {
        "omega": 0.5,
        "N_up": 1,
        "N_dn": 1
      },
      "n_sites": 2,
      "boundary": "O",
      "instance_id": "QDot2D/harmonic_2_O_1_1_w0.5"
    },
    "sourceNote": "Table I, row N = 2, ω = 0.5, column RBM; sources/2210.00365.txt line 898; version read: arXiv text (sources/2210.00365.txt); journal version read 2026-11-28 (publisher PDF), the same digits: Front. Phys. 11, 1061580 (2023), Table 2 | Eq. (4): H = 1/2 sum_i [ -nabla_i^2 + ω^2 r_i^2 + sum_{j≠i} 1/r_ij ] (the bracket encloses the pair sum, PDF p. 3), the instance's Hamiltonian; 'natural units' (ref. [15]); Table I caption: 'The energy is given in Hartree units, and the numbers in parenthesis are the statistical uncertainties in the last digit'; total energies, no conversion."
  },
  {
    "w": "0.5",
    "ref": "main",
    "sha": "e6230402955a609cb19550636f356a923b7fabc0",
    "header": {
      "model": "QDot2D",
      "lattice": "harmonic",
      "params": {
        "omega": 0.5,
        "N_up": 1,
        "N_dn": 1
      },
      "n_sites": 2,
      "boundary": "O",
      "instance_id": "QDot2D/harmonic_2_O_1_1_w0.5"
    },
    "sourceNote": "Table I, row N = 2, ω = 0.5, column RBM; sources/2210.00365.txt line 898; version read: arXiv text (sources/2210.00365.txt); journal version read 2026-11-28 (publisher PDF), the same digits: Front. Phys. 11, 1061580 (2023), Table 2 | Eq. (4): H = 1/2 sum_i [ -nabla_i^2 + ω^2 r_i^2 + sum_{j≠i} 1/r_ij ] (the bracket encloses the pair sum, PDF p. 3), the instance's Hamiltonian; 'natural units' (ref. [15]); Table I caption: 'The energy is given in Hartree units, and the numbers in parenthesis are the statistical uncertainties in the last digit'; total energies, no conversion."
  },
  {
    "w": "1",
    "ref": "8f93cdc52874c5da118c520485f6ce9b5d2eda16",
    "sha": "6ad033ddf2847e528e806f8d5d89f62dff9de09f",
    "header": {
      "model": "QDot2D",
      "lattice": "harmonic",
      "params": {
        "omega": 1,
        "N_up": 1,
        "N_dn": 1
      },
      "n_sites": 2,
      "boundary": "O",
      "instance_id": "QDot2D/harmonic_2_O_1_1_w1"
    },
    "sourceNote": "Table I, row N = 2, ω = 1.0, column RBM; sources/2210.00365.txt line 899; version read: arXiv text (sources/2210.00365.txt); journal version read 2026-11-28 (publisher PDF), the same digits: Front. Phys. 11, 1061580 (2023), Table 2 | Eq. (4): H = 1/2 sum_i [ -nabla_i^2 + ω^2 r_i^2 + sum_{j≠i} 1/r_ij ] (the bracket encloses the pair sum, PDF p. 3), the instance's Hamiltonian; 'natural units' (ref. [15]); Table I caption: 'The energy is given in Hartree units, and the numbers in parenthesis are the statistical uncertainties in the last digit'; total energies, no conversion."
  },
  {
    "w": "1",
    "ref": "main",
    "sha": "6ad033ddf2847e528e806f8d5d89f62dff9de09f",
    "header": {
      "model": "QDot2D",
      "lattice": "harmonic",
      "params": {
        "omega": 1,
        "N_up": 1,
        "N_dn": 1
      },
      "n_sites": 2,
      "boundary": "O",
      "instance_id": "QDot2D/harmonic_2_O_1_1_w1"
    },
    "sourceNote": "Table I, row N = 2, ω = 1.0, column RBM; sources/2210.00365.txt line 899; version read: arXiv text (sources/2210.00365.txt); journal version read 2026-11-28 (publisher PDF), the same digits: Front. Phys. 11, 1061580 (2023), Table 2 | Eq. (4): H = 1/2 sum_i [ -nabla_i^2 + ω^2 r_i^2 + sum_{j≠i} 1/r_ij ] (the bracket encloses the pair sum, PDF p. 3), the instance's Hamiltonian; 'natural units' (ref. [15]); Table I caption: 'The energy is given in Hartree units, and the numbers in parenthesis are the statistical uncertainties in the last digit'; total energies, no conversion."
  },
  {
    "w": "0.01",
    "ref": "8f93cdc52874c5da118c520485f6ce9b5d2eda16",
    "sha": "e113c7317bbe54744b2072b4420424aa37d5a7c8",
    "header": {
      "model": "QDot2D",
      "lattice": "harmonic",
      "params": {
        "omega": 0.01,
        "N_up": 1,
        "N_dn": 1
      },
      "n_sites": 2,
      "boundary": "O",
      "instance_id": "QDot2D/harmonic_2_O_1_1_w0.01"
    },
    "sourceNote": "Table 6.5, N = 2, ω = 0.01, column EVMC; thesis PDF read 2026-11-29 (University of Oslo repository, hdl:10852/37167); no arXiv version or DOI | Eqs. (5.18)-(5.19), (5.24)-(5.25): H = sum_i (-1/2 nabla_i^2 + 1/2 ω^2 r_i^2) + sum_{i<j} 1/r_ij, 'atomic units ... ħ = e = m_e = 4πε0 = 1', the instance's Hamiltonian; Table 6.5 'Ground state energy results for two-dimensional N-electron quantum dots with frequency ω'; closed shells; total energies, no conversion."
  },
  {
    "w": "0.01",
    "ref": "main",
    "sha": "e113c7317bbe54744b2072b4420424aa37d5a7c8",
    "header": {
      "model": "QDot2D",
      "lattice": "harmonic",
      "params": {
        "omega": 0.01,
        "N_up": 1,
        "N_dn": 1
      },
      "n_sites": 2,
      "boundary": "O",
      "instance_id": "QDot2D/harmonic_2_O_1_1_w0.01"
    },
    "sourceNote": "Table 6.5, N = 2, ω = 0.01, column EVMC; thesis PDF read 2026-11-29 (University of Oslo repository, hdl:10852/37167); no arXiv version or DOI | Eqs. (5.18)-(5.19), (5.24)-(5.25): H = sum_i (-1/2 nabla_i^2 + 1/2 ω^2 r_i^2) + sum_{i<j} 1/r_ij, 'atomic units ... ħ = e = m_e = 4πε0 = 1', the instance's Hamiltonian; Table 6.5 'Ground state energy results for two-dimensional N-electron quantum dots with frequency ω'; closed shells; total energies, no conversion."
  }
]
## Inputs checks
[
  {
    "w": "0.1",
    "L": "440791888014071998306837384094753973018403879/1000000000000000000000000000000000000000000000",
    "Leq": true,
    "U": "11019797200351799957670934602368849325460097/25000000000000000000000000000000000000000000",
    "Ueq": true,
    "grid": true,
    "qmax": 1000000000000,
    "tangentGrid": 108,
    "tangentGridError": 0
  },
  {
    "w": "0.28",
    "L": "127705501700064646673274205743428938333061629/125000000000000000000000000000000000000000000",
    "Leq": true,
    "U": "1021644013600517173386193645947431506664493033/1000000000000000000000000000000000000000000000",
    "Ueq": true,
    "grid": true,
    "qmax": 1000000000000,
    "tangentGrid": 104,
    "tangentGridError": 0
  },
  {
    "w": "0.5",
    "L": "1659772149994297/1000000000000000",
    "Leq": true,
    "Ueq": true,
    "grid": true,
    "qmax": 1000000000000,
    "tangentGrid": 103,
    "tangentGridError": 0
  },
  {
    "w": "1",
    "L": "3",
    "Leq": true,
    "Ueq": true,
    "grid": true,
    "qmax": 1000000000000,
    "tangentGrid": 101,
    "tangentGridError": 0
  },
  {
    "w": "0.01",
    "L": "9229380097046018801735584029169253376585679/125000000000000000000000000000000000000000000",
    "Leq": true,
    "U": "73835040776368150413884672233354027012685433/1000000000000000000000000000000000000000000000",
    "Ueq": true,
    "grid": true,
    "qmax": 1000000000000,
    "tangentGrid": 126,
    "tangentGridError": 0
  }
]
## Alternate exact row outputs (1e15 ticks)
[
  {
    "w": "0.1",
    "pairs": 400,
    "rawContained": 4,
    "gradientActionOverlap": true,
    "endpoints": 21,
    "lambda": [
      "3162277660168379",
      "3162277660168380"
    ],
    "Erel1": [
      "3725418677642118",
      "3725418677642119"
    ],
    "Erel1squared": [
      "13879803502967784",
      "13879803502967785"
    ],
    "varianceUpper": "1059179243032",
    "c0": [
      "169669825225616",
      "169669825225617"
    ],
    "radialFirstPole": [
      "4228280755718323",
      "4228280755718324"
    ],
    "m1SecondPole": [
      "5052100700185842",
      "5052100700185843"
    ],
    "templeDen": "1326682022543723",
    "templeRelLower": "3724620310569200",
    "tripletTotalUpper": "472541867764212",
    "tripletTotalLower": "472462031056920",
    "ground15": [
      "440791888014071",
      "440791888014072"
    ],
    "m0RadTotalLower": "522828075571832",
    "comPoleLower": "540791888014071",
    "marginRadLower": "50286207807620",
    "marginComLower": "68250020249860",
    "freeM0RadPoleLower": "400000000000000",
    "freeRadMarginLower": "-72541867764212",
    "groundToM1VirialLower": "13421310281196",
    "gapUpper": "31749979750140",
    "gapLower": "31670143042848"
  },
  {
    "w": "0.28",
    "pairs": 400,
    "rawContained": 4,
    "gradientActionOverlap": true,
    "endpoints": 21,
    "lambda": [
      "1889822365046136",
      "1889822365046137"
    ],
    "Erel1": [
      "3083826760980407",
      "3083826760980408"
    ],
    "Erel1squared": [
      "9511032696930488",
      "9511032696930489"
    ],
    "varianceUpper": "1045205191575",
    "c0": [
      "196238553566052",
      "196238553566053"
    ],
    "radialFirstPole": [
      "3748211389393992",
      "3748211389393993"
    ],
    "m1SecondPole": [
      "4634187807965168",
      "4634187807965169"
    ],
    "templeDen": "1550361046984761",
    "templeRelLower": "3083152592086905",
    "tripletTotalUpper": "1143471493074515",
    "tripletTotalLower": "1143282725784333",
    "ground15": [
      "1021644013600517",
      "1021644013600518"
    ],
    "m0RadTotalLower": "1329499189030317",
    "comPoleLower": "1301644013600517",
    "marginRadLower": "186027695955803",
    "marginComLower": "158172520526002",
    "freeM0RadPoleLower": "1120000000000000",
    "freeRadMarginLower": "-23471493074515",
    "groundToM1VirialLower": "45398140314305",
    "gapUpper": "121827479473998",
    "gapLower": "121638712183816"
  },
  {
    "w": "0.5",
    "pairs": 400,
    "rawContained": 4,
    "gradientActionOverlap": true,
    "endpoints": 21,
    "lambda": [
      "1414213562373095",
      "1414213562373096"
    ],
    "Erel1": [
      "2827869061794133",
      "2827869061794134"
    ],
    "Erel1squared": [
      "7997702614103601",
      "7997702614103602"
    ],
    "varianceUpper": "859183451171",
    "c0": [
      "208585416123204",
      "208585416123205"
    ],
    "radialFirstPole": [
      "3564082869449299",
      "3564082869449300"
    ],
    "m1SecondPole": [
      "4477505917380989",
      "4477505917380990"
    ],
    "templeDen": "1649636855586856",
    "templeRelLower": "2827348229922403",
    "tripletTotalUpper": "1913934530897067",
    "tripletTotalLower": "1913674114961201",
    "ground15": [
      "1659772149994297",
      "1659772149994302"
    ],
    "m0RadTotalLower": "2282041434724649",
    "comPoleLower": "2159772149994297",
    "marginRadLower": "368106903827583",
    "marginComLower": "245837619097230",
    "freeM0RadPoleLower": "2000000000000000",
    "freeRadMarginLower": "86065469102933",
    "groundToM1VirialLower": "88405790557144",
    "gapUpper": "254162380902770",
    "gapLower": "253901964966899"
  },
  {
    "w": "1",
    "pairs": 400,
    "rawContained": 4,
    "gradientActionOverlap": true,
    "endpoints": 21,
    "lambda": [
      "1000000000000000",
      "1000000000000000"
    ],
    "Erel1": [
      "2596500613671298",
      "2596500613671299"
    ],
    "Erel1squared": [
      "6742416112640021",
      "6742416112640022"
    ],
    "varianceUpper": "600675844592",
    "c0": [
      "218941115266315",
      "218941115266316"
    ],
    "radialFirstPole": [
      "3401528043269843",
      "3401528043269844"
    ],
    "m1SecondPole": [
      "4337350922379593",
      "4337350922379594"
    ],
    "templeDen": "1740850308708294",
    "templeRelLower": "2596155566287507",
    "tripletTotalUpper": "3596500613671299",
    "tripletTotalLower": "3596155566287507",
    "ground15": [
      "3000000000000000",
      "3000000000000000"
    ],
    "m0RadTotalLower": "4401528043269843",
    "comPoleLower": "4000000000000000",
    "marginRadLower": "805027429598545",
    "marginComLower": "403499386328701",
    "freeM0RadPoleLower": "4000000000000000",
    "freeRadMarginLower": "403499386328701",
    "groundToM1VirialLower": "192566871491329",
    "gapUpper": "596500613671299",
    "gapLower": "596155566287507"
  },
  {
    "w": "0.01",
    "pairs": 400,
    "rawContained": 4,
    "gradientActionOverlap": true,
    "endpoints": 21,
    "lambda": [
      "10000000000000000",
      "10000000000000000"
    ],
    "Erel1": [
      "6528071215017695",
      "6528071215017696"
    ],
    "Erel1squared": [
      "42615782219423060",
      "42615782219423061"
    ],
    "varianceUpper": "68431080452",
    "c0": [
      "90030074346022",
      "90030074346023"
    ],
    "radialFirstPole": [
      "6562205480245124",
      "6562205480245125"
    ],
    "m1SecondPole": [
      "7162305719691912",
      "7162305719691913"
    ],
    "templeDen": "634234504674216",
    "templeRelLower": "6527963319468104",
    "tripletTotalUpper": "75280712150177",
    "tripletTotalLower": "75279633194681",
    "ground15": [
      "73835040776368",
      "73835040776369"
    ],
    "m0RadTotalLower": "75622054802451",
    "comPoleLower": "83835040776368",
    "marginRadLower": "341342652274",
    "marginComLower": "8554328626191",
    "freeM0RadPoleLower": "40000000000000",
    "freeRadMarginLower": "-35280712150177",
    "groundToM1VirialLower": "765923016969",
    "gapUpper": "1445671373809",
    "gapLower": "1444592418312"
  }
]
## Reproducible hosted verifier
Use author inputs.json and rows.json at immutable blobs above, parse JSON, evaluate independent(p,r) per matching row. All interval arithmetic BigInt, no transcendental floating point.
```js
function independent(p,r){
const S=10n**105n, M=10n**15n, fail=(x,m)=>{if(!x)throw Error(m)},F=(a,b)=>{fail(b>0n,"denom");return a/b-(a<0n&&a%b!==0n?1n:0n)},C=(a,b)=>-F(-a,b),I=(a,b=1n)=>[F(BigInt(a)*S,BigInt(b)),C(BigInt(a)*S,BigInt(b))],Z=I(0),O=I(1),plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>{let z=a.flatMap(x=>b.map(y=>x*y)).sort((x,y)=>x<y?-1:x>y?1:0);return[F(z[0],S),C(z[3],S)]},div=(a,b)=>{fail(b[0]>0n,"positive divisor");let lo=a.flatMap(x=>b.map(y=>F(x*S,y))),hi=a.flatMap(x=>b.map(y=>C(x*S,y)));return[lo.reduce((x,y)=>x<y?x:y),hi.reduce((x,y)=>x>y?x:y)]},scale=(a,n,d=1n)=>mul(a,I(n,d)),pow=(a,k)=>{let z=O;for(let i=0;i<k;i++)z=mul(z,a);return z},parse=x=>{let s=String(x);if(s.includes("/"))return I(...s.split("/").map(BigInt));let [a,b=""]=s.split(".");return I(BigInt(a+b),10n**BigInt(b.length))};
function isqrt(n){fail(n>=0n,"sqrt");let lo=0n,hi=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(hi-lo>1n){let m=(hi+lo)/2n;if(m*m<=n)lo=m;else hi=m}fail(lo*lo<=n&&(lo+1n)*(lo+1n)>n,"root witness");return lo}
function sqrt(a){let lo=isqrt(a[0]*S),hi=isqrt(a[1]*S);return[lo,hi+(hi*hi===a[1]*S?0n:1n)]}
function atan(n){let sum=Z;for(let k=0;k<180;k++)sum=plus(sum,I(k%2?-1:1,BigInt(2*k+1)*BigInt(n)**BigInt(2*k+1)));return[sum[0],sum[1]+I(1,361n*BigInt(n)**361n)[1]]}
const pi=scale(plus(atan(2),atan(3)),4),w=parse(p.w),lam=div(O,sqrt(w));fail(p.a.length===20&&p.q.length===20&&p.q.every(Number.isSafeInteger),"trial");
const fact=n=>{let v=1n;for(let j=2;j<=n;j++)v*=BigInt(j);return v},df=n=>{let v=1n;for(let j=n;j>=1;j-=2)v*=BigInt(j);return v};
function moment(k,s){if(k%2===0){let j=k/2;return div(I(fact(j),2),pow(s,j+1))}let j=(k+1)/2;return mul(div(I(df(2*j-1),2n**BigInt(j+1)),pow(s,j)),sqrt(div(pi,s)))}
let N=Z,H=Z,HH=Z,Hop=Z,pairs=0;let a=p.a.map(parse),q=p.q.map(BigInt);
function action(a){return [lam,scale(a,8),Z,sub(I(1,4),scale(pow(a,2),4))]}
for(let i=0;i<a.length;i++)for(let j=0;j<a.length;j++){
let s=plus(a[i],a[j]),m=Array.from({length:7},(_,k)=>moment(k,s)), v=q[i]*q[j];pairs++;
let h=plus(plus(scale(m[0],2),scale(mul(s,m[2]),-2)),mul(plus(scale(mul(a[i],a[j]),4),I(1,4)),m[4]));h=plus(h,mul(lam,m[1]));N=plus(N,scale(m[2],v));H=plus(H,scale(h,v));let ci=action(a[i]),cj=action(a[j]),hh=Z,ho=Z;for(let k of [0,1,3]){ho=plus(ho,mul(cj[k],m[k+1]));for(let l of [0,1,3])hh=plus(hh,mul(mul(ci[k],cj[l]),m[k+l]))}HH=plus(HH,scale(hh,v));Hop=plus(Hop,scale(ho,v))}
let overlaps=(a,b)=>a[0]<=b[1]&&b[0]<=a[1];fail(overlaps(H,Hop),"gradient and action expectations disagree");fail(N[0]>0n,"norm");
function contains(a,b,scale){return BigInt(a[0])*S<=b[0]*scale&&BigInt(a[1])*S>=b[1]*scale}
for(let [k,v] of [["exactN",N],["exactH",H],["exactH2",HH],["pi",pi]])fail(contains(r[k],v,10n**70n),k+" raw enclosure");
let E=div(H,N),E2=div(HH,N),varI=sub(E2,mul(E,E)),x0=parse(p.tangent),c=sub(I(1,4),div(lam,scale(pow(x0,3),2))),shift=div(scale(lam,3),scale(x0,2));fail(c[0]>0n,"oscillator coeff");
let B0=plus(scale(sqrt(c),6),shift),B1=plus(scale(sqrt(c),8),shift),den=sub(B1,E);fail(den[0]>0n&&varI[0]>=0n,"Temple gap/variance");
let lower=sub(E,div(varI,den)),totalU=mul(w,plus(O,E)),totalL=mul(w,plus(O,lower)),groundL=parse(p.L),groundU=parse(p.U),gapL=sub(totalL,groundU),gapU=sub(totalU,groundL),rad=mul(w,plus(O,B0)),com=plus(groundL,w),marginR=sub(rad,totalU),marginC=sub(com,totalU),free=sub(scale(w,4),totalU),vir=div(w,scale(E,2));
const floor=a=>String(F(a[0]*M,S)),ceil=a=>String(C(a[1]*M,S)),out=a=>[floor(a),ceil(a)];let summaries={lambda:out(lam),Erel1:out(E),Erel1squared:out(E2),varianceUpper:ceil(varI),c0:out(c),radialFirstPole:out(B0),m1SecondPole:out(B1),templeDen:floor(den),templeRelLower:floor(lower),tripletTotalUpper:ceil(totalU),tripletTotalLower:floor(totalL),ground15:[floor(groundL),ceil(groundU)],m0RadTotalLower:floor(rad),comPoleLower:floor(com),marginRadLower:floor(marginR),marginComLower:floor(marginC),freeM0RadPoleLower:floor(scale(w,4)),freeRadMarginLower:floor(free),groundToM1VirialLower:floor(vir),gapUpper:ceil(gapU),gapLower:floor(gapL)};
for(let [k,v] of Object.entries(summaries))fail(JSON.stringify(v)===JSON.stringify(r[k]),k+" endpoint mismatch "+JSON.stringify(v)+" vs "+JSON.stringify(r[k]));
fail(gapL[0]>vir[1]&&marginR[0]>S/10000n&&marginC[0]>S/10000n,"gate");fail((free[0]>=S/10000n)===r.freeRadPass,"free control");
return {w:p.w,pairs,rawContained:4,gradientActionOverlap:true,endpoints:Object.keys(summaries).length,...summaries};
}
```
