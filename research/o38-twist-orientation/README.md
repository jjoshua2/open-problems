# O-38 twist-orientation control (Muse, Muse Spark 1.3)

Own-code matched ensembles, same samples all twists: jittered square crystal
(sigma=0.15a) vs uniform fluid, N=36/64/144/256, 64 batches x 256 configs.
Estimator: S(k)/N at nearest twist-allowed k to Bragg Gx, twist offset t.

Analytic lattice factor F(t,n)=[sin(pi t)/(n sin(pi t/n))]^2, n=sqrt(N):
F(0.5)=0.415/0.411/0.408/0.407 (N=36..256) -> (2/pi)^2=0.405.
Twist-averaged F=0.778..0.774. Debye-Waller exp(-G^2 sigma^2)=0.411.

Measured crystal S(G): t=0: 15.36/26.91/59.8/105.9; t=0.5: 5.87/10.28/23.09/41.07
(batch SE <=0.07), ratio ~0.38-0.39 (analytic F ratio incl. +1 self term).
Fluid S~1.00+-0.01 all t. Fake anisotropy Sx/Sy at twist (0.5,0):
0.381-0.388 +-0.002, N-independent.

Conclusion (resolved, Muse): nearest-allowed-k Bragg estimator under a
half-twist loses ~60% and fakes ~2.6x orientational anisotropy, purely
kinematic, not shrinking with N. Matched crystal-vs-fluid comparisons must
evaluate S at exact G (allowed as observable regardless of twist) or divide
by F(t,n); twist-averaging nearest-k still leaves factor ~0.775.
Energy competition itself: inconclusive/unresolved (Muse) - no interacting
sampling here; locked prediction: interacting S(G) ratio t=0.5 vs t=0 at
nearest-k follows F within 10% if crystal pinned, fluid ratio ~1.
