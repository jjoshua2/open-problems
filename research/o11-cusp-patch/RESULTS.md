# O-11 local determinant cusp patch energy (research only)
Own SJ-backflow state, N=10 (5+5), rs=10, square Gamma. eta_par(0)=0.03, eta_par'(0)=0.004.
Patch eta* = eta - eta'(0) r (1-r/(0.08 rs))_+^3 (smooth_eta form, read as text at 30daf3f, reimplemented).
Contact slope (forced parallel pair, target 0.2708 incl Jastrow offset): unpatched 0.27638+-0.00034, patched 0.27070+-0.00029.
Direct 8 chains x200 configs/arm: diff +1973+-1540 uHa/e (unresolved; absolute E offset by Ewald constant, not quoted).
Paired reweight on unpatched chains: diff exactly 0.0, ESS=1.0 all chains -- no sampled parallel pair inside patch range 0.8 bohr in 1600 configs.
Conclusion: slope repair works, energy leverage below detection at this size/density, consistent F-068. Contact-biased umbrella needed for a bound <1 uHa/e.
Repeat: python3 patch_test.py (~6 min)
