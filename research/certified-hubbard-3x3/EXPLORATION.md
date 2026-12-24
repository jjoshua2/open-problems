# Alternative 2×4 pair-gauge exploration (not a certified advancement)

Before increasing cluster width to 3×3, we optimized nine balanced spin/density/diagonal hopping operator gauges on the old weighted 2×4 Hubbard cluster. Numerical SLSQP predicted -1.03182962547/site versus prior certified -1.032544 (about 0.0007144/site potential). The improvement is much smaller than the 3×3 result. We deliberately did not spend more time certifying it, and do not register it as a bound. Source is retained in prior_2x4_pair_gauge_explore.py for future ideas. Its spin-exchange sign in the spin-separated Fock basis is minus the product of same-spin hopping parities. No public claim is made.

Initial t-J pair and triple optimizers reached their configured iteration limits. This did not invalidate their subsequently exact PSD-checked rounded coefficients. The 10-site independent bond component search also hit the iteration cap, and its rounded certificate passed; optimizer convergence is not proof.
