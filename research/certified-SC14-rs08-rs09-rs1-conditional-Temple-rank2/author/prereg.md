{
  "actual": [
    "HEG3D/sc_14_P_7_7_0.8",
    "HEG3D/sc_14_P_7_7_0.9",
    "HEG3D/sc_14_P_7_7_1"
  ],
  "groundTargets": {
    "depletion": 0.03,
    "meanOutside": 0.06
  },
  "meanTargets": [
    {
      "rs": ".8",
      "R": "14.99271382",
      "printedSE": ".0010536302",
      "method": "VMC SJB"
    },
    {
      "rs": ".9",
      "R": "10.85596092",
      "printedSE": ".000791469",
      "method": "VMC SJB"
    },
    {
      "rs": "1",
      "R": "7.958976",
      "printedSE": ".0004",
      "method": "FCIQMC CBS"
    },
    {
      "rs": "1",
      "R": "7.96391",
      "printedSE": ".0000196",
      "method": "VMC FermiNet16"
    }
  ],
  "thresholds": {
    "arbitraryDepletion": 0.005,
    "varianceStd": [
      ".01",
      ".005",
      ".002"
    ],
    "conditionalTempleWidth": "<=2 printed sigma",
    "gain": "10x narrower vs existing rigorous interval"
  },
  "controls": "same-cell signed/generic dimensionless R8/R24 fixed, exact mean-only vs residual, HF rayleigh above pole nonwin, no actual sampled mean/variance assumption",
  "scope": "finite ground S0/P0 inherited, no new actual E bound without qualified independent mean/residual"
}