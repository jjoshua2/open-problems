Finite exact geometry/path screen on pinned #344543 source; first failure from signed stride44 decode, corrected v2 below. Original exact witness unchanged.
{
  "square_finite_audit_code": "d6aad211cdd690de9c3028bcf0fdb640c6e6ce86",
  "square_finite_audit_v2": "aaad33a6db9303a8948f469616d36d23ff2c99d3",
  "square_finite_weighted_code": "5336e89b5966b65aea21540fa7bded6b47dc8ceb"
}
FAILURE:
SOURCE 192986 505625a8537e4ee4f74c06ffc3eff1594dbdf064
form dimensions [312, 301, 324, 313, 629, 170, 160, 160, 151, 316, 276, 472, 277, 92, 77, 44, 44, 44, 44, 44] moments 42828 entries 7942134
FINITE GEOMETRY PASS 320 stationary triples 484 wave operator pairs 8 max support span 7 max shift
Traceback (most recent call last):
  File "<string>", line 14, in <module>
  File "finite_geometry_audit.py", line 76, in <module>
AssertionError

PASS:
SOURCE 192986 505625a8537e4ee4f74c06ffc3eff1594dbdf064
form dimensions [312, 301, 324, 313, 629, 170, 160, 160, 151, 316, 276, 472, 277, 92, 77, 44, 44, 44, 44, 44] moments 42828 entries 7942134
FINITE GEOMETRY PASS 320 stationary triples 484 wave operator pairs 8 max support span 7 max shift
MATCHINGS 42826 distinct supports 21998
PATH HIST 24 [(0, 153), (2, 23), (4, 108), (6, 160), (8, 44), (10, 890), (12, 6), (16, 41442)] miss 136 [((0, 0), (0, 12)), ((0, 0), (0, 13)), ((0, 0), (0, 14))]
FINITE PAIR FALLBACK 24 unresolved 4 [((0, 0), (0, 12)), ((0, 0), (12, -12)), ((0, 0), (0, 12), (0, 1), (0, 13)), ((0, 0), (0, 12), (1, 0), (1, 12))]
PATH HIST 48 [(2, 3), (4, 5), (6, 32), (8, 27), (10, 83), (12, 8), (14, 113), (16, 42555)] miss 0 []
PATH HIST 72 [(2, 1), (4, 2), (6, 7), (8, 17), (10, 21), (12, 27), (14, 24), (16, 42727)] miss 0 []
PATH HIST 96 [(4, 1), (6, 4), (10, 3), (14, 24), (16, 42794)] miss 0 []

Official sources:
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