{
  "actual": [
    "Heisenberg/square_16_P",
    "J1J2/square_16_P_0.4",
    "J1J2/square_16_P_0.6"
  ],
  "prior": [
    "9af237c2901c861b43b6952eff1470706c22703b",
    "2cd20624e92d9f9f133c021e576f836cb15f9fd3",
    "038fb465a0b815f8b13745f11cbfcf1b519b1edf"
  ],
  "test": "All smaller side sizes1..7 plus prior balanced via generalized rank zeta. Every cut true pure linear entropy≥.5 (least exactly .5 from one-site) if proved; fallback all-cut positive≥.2. Rank lower from purity only, no entanglement depth inference. Odd-side SU2 universal lower .5 as matched.",
  "heldoutMasks": [
    3,
    33,
    51,
    165,
    119,
    1445
  ],
  "heldout": "NN and diagonal two-site; plaquette/checker subset4; rectangle/scattered6. All18 exact Gram; .05 histogram-to-actual upper discrepancy in >=12/18, optimal moment-only improvement≥.05 in >=9/18; preserve any failures. Predictor across model/cut only, not actual general order.",
  "budget": "same q three states, all cuts 32767 complement pairs, exact BigInt transform; Gram only six named each; no new fit/VM"
}