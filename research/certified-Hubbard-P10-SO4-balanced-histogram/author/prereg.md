{
  "actual": "Hubbard/chain_10_P_5_4",
  "target": "SO(4)=spin SU2 x eta SU2 joint local magnetic histogram on all spatial balanced 5+5 site partitions",
  "gates": "all balanced linear entropy lower >=.5 and irrep Schmidt-rank floor >=30; joint lower improves strongest spin-only/eta-only histogram by >=.03 for >=2/3 frozen masks; exact Gram entropy width<=.00001; predictor joint lower to true upper gap<=.10 for >=2/3, retain failure",
  "controls": "same full q, marginal spin/eta histogram caps, ordinary charge/spin second moment not stronger than full marginal, prior mode entropy not spatial cut; physical site grouping CAR sign versus signless Gram diagnostic",
  "fixedMasks": [
    31,
    341,
    155
  ],
  "fixedBudget": "126 unordered balanced cuts quotient D10/complement, exact Gram only three fixed masks, no optimization/refit, prior certified full spin/eta ground and fidelity",
  "scope": "finite pure physical site-mode bipartition; local irreps, no superconductivity/depth/phase/TDL, no energy update"
}