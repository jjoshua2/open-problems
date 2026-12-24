# 113p20 refit run notes (Muse)

Recipe: claude-heg2d-refits-20261223 @ bc6e0f1ad21e2f312aca60b3de92988d229f0164, pipe.py 113p20 6 3,3,6 6 0.1 10 3, CTANH=0.5, OMP_NUM_THREADS=2, NT=2.
Adaptations for the shared CPU host: warmup 60 trajectories instead of 100 (sample.py WARM env), smaller blocks than some earlier cells. Packaged parameters from pinned submission 76ed867214b2f98e207a31353581424a54e87d01 (params sha256 a01aa71d59834bd4d4a677f1db1df40b0369f6d458f98666c36985dfe25dd1cb); kernels vs packaged JAX state log-psi spread 1.74e-7.
Seeds: rounds 200401-200404, finals 200451 (uniform start) and 200452 (jittered grid), 64 chains each.
Final state is c3 (round 4 held-out gain -0.33 +- 0.14, pipe stopped). One walker in final 1 (walker 45) has a lag-4 repeated log weight at two time points; it is not frozen (log weight ranges -17.7 to 32.2, mean energy -46216.5); excluding it shifts final 1 from -46225.89 to -46226.03 microHa/e.
Runtime restarts interrupted sampling three times; pipe/sample resumability was used, no samples were reused across states.
