---
title: Forecast a new density from one sampled density
state: works
models: HEG2D
formulas: cost-ratio-density-transport, zero-integral-density-reweighting
code: density-reweighting-star, collective-oscillator
carries_to: HEG3D, Hubbard, J1J2
carry_tried: no
experiments: E-060, V-061, E-087, E-169, F-093
added: 2026-12-23, Claude
---

**The idea:** Measure the costs and their slope in log r_s once. Extrapolate the ratios to the interaction, or reweight the old configurations to the new density.

**Where it stands:** First-order ratios passed locked tests at 25+1 electrons from r_s 22 to 14 and at 45 electrons from 22 to 35. Reweighting with the zero-integral term was best for small steps. Both degrade fast beyond a factor of about 1.6. A regression across sizes by spin class missed the separate costs.

**Other problems** (our inference, not tested): Reweighting saved samples to a nearby parameter works for any Hamiltonian. Use it to scan U, J2/J1 or field from one run. Keep steps small enough that the effective sample size stays high.

**Not tried yet:** Second-order curvature of the ratios, best on a different shell (O-24).
