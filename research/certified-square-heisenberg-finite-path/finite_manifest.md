# Frozen finite square Heisenberg row manifest (four proofs)
Complete exact proof + source + arithmetic receipt: 53687199d3e34280d9bf79def43b703a6bea9af2.
Exact path geometry replay, official source JSONs, failed initial signed coordinate decode and corrected pass: 1e69cf871af5d2a716e6f91550e44bdacb6dee93.
Corrected path/geometry audit source: aaad33a6db9303a8948f469616d36d23ff2c99d3, exec after source blob 505625a8537e4ee4f74c06ffc3eff1594dbdf064 in namespace __name__='audit' so main not run. Complete original TDL exact A/B/S replay receipt 567adfa90f8dce1da70e641b61a0a048735696ab. Exact same totals re-reconstructed in subset replay; uniform charge finite result not reliant upon failed continuation. Prior analytic/source/normalization audit 8a9a20827adbcb5b5966daa2a741a25a9e04d63d.

The four unresolved L24 labels (coordinates after signed stride44 decode; adjacent coordinate pairs are matching pairs, axes assigned successively):
1. ((0,0),(0,12))
2. ((0,0),(12,-12))
3. ((0,0),(0,12),(0,1),(0,13))
4. ((0,0),(0,12),(1,0),(1,12))
These are periodic antipodal supports. For L24 use |m|≤1 uniformly, so no assumption whatsoever on them; no weighted tighter charge. L48/72 every label has at least path2; L96 every label at least path4. Uniform charge 707106782/1e9 (≥sqrt2/2 exact square), 683012702/1e9 (≥(1+sqrt3)/4 exact square), respectively. All paths independently verified physical adjacent intersection=1, nonadjacent empty, before and after finite modulo reduction, each actual word injective. Source finite Gram/reflection/commutator geometry and exact periodic weights independently passed and detailed in full receipt. Finite Clifford norm derivation in full receipt: for even n physical anticommuting path, choose C0=product P_j even-numbered j; C0 anticommutes only P1, commutes P2..Pn. Define Cj=i^j C0 P1...Pj; Hermitian involutions pairwise anticommute, Pj=-i C_{j-1}Cj, norm of sum ≤ sum positive eigenvalues of n+1 path adjacency. Physical norm bounds apply on finite torus and require no fictitious extra physical predecessor. No thermodynamic limit taken and no 2/pi used. The exact lower expression is -3(A+c_L S)/(2B), downward decimal floor 1e-9; raw total=4*L²*floor. Rows and official exact blob SHA pin/current:
[
  {
    "L": 24,
    "instance": "Heisenberg/square_576_P",
    "charge": "1/1",
    "exact": "-30761395383341006079706461590301602501421748683/45666178258233878548574441631807433231369552688",
    "lower": "-673614403/1000000000",
    "storage_total": "-6062529627/3906250",
    "value": -0.673614403,
    "improvement": 0.00140690848,
    "official": {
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
    }
  },
  {
    "L": 48,
    "instance": "Heisenberg/square_2304_P",
    "charge": "353553391/500000000",
    "exact": "-15380366565340527468951259117365992880979307479092548997/22833089129116939274287220815903716615684776344000000000",
    "lower": "-673599901/1000000000",
    "storage_total": "-12124798218/1953125",
    "value": -0.673599901,
    "improvement": 0.00142141048,
    "official": {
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
    }
  },
  {
    "L": 72,
    "instance": "Heisenberg/square_5184_P",
    "charge": "353553391/500000000",
    "exact": "-15380366565340527468951259117365992880979307479092548997/22833089129116939274287220815903716615684776344000000000",
    "lower": "-673599901/1000000000",
    "storage_total": "-54561591981/3906250",
    "value": -0.673599901,
    "improvement": 0.00142141048,
    "official": {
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
    }
  },
  {
    "L": 96,
    "instance": "Heisenberg/square_9216_P",
    "charge": "341506351/500000000",
    "exact": "-15380339326115464436582384745675073784160268294278805317/22833089129116939274287220815903716615684776344000000000",
    "lower": "-168399677/250000000",
    "storage_total": "-48499106976/1953125",
    "value": -0.673598708,
    "improvement": 0.00142260348,
    "official": {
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
  }
]
No-wave/n12-only fixed witness subset negative screened in same full receipt, excluded. Further reoptimization separate exploratory lane only. No public refs edited.
