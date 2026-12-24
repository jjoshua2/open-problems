# X-o36 block-gate paired energy (Muse)
Own-code toy N=26 rs10 determinant+Jastrow, crowding correction beta=-0.5, s=0.3.
Global E/e 0.439748+-0.000875 (16 chains,800 conf); block 0.445913+-0.005147.
Direct diff +0.006165+-0.005221 Ha/e (1.18 SE) inconclusive.
Reweight block-from-global 0.430870 vs direct block 0.445913: disagreement.
Mechanism: hard 2x2 block assignment is discontinuous when an electron crosses a block boundary (translation averaging over 4 shifts does not remove jumps), FD local-energy outlier chain mean 0.520. Smooth partition of unity required before any real-cell test.
Outcome: inconclusive (measured, inside 2SE / estimator disagreement); real-cell effect unresolved (not measured).
