# Finite Kitaev parity-resolved thermal trace and crossover

Actual periodic 3×4 (24-spin) rectangular and hex24 (24-spin) isotropic ferromagnetic K=-1 cases, source geometry and units from [previous independently audited periodic proof](../certified-kitaev-periodic-physical-flux). The physical spin Hamiltonian is 1/4 of raw Pauli total, so beta_raw=1/(4T). This does **not** modify energy bounds. All 8192 gauge orbits each have exactly 2048 physical matter states: physical dimension 2^24. Projection parity and zero singular mode handled exactly; no extra gauge multiplicity. Author dyadic SVD proposals are enclosed by polar Gram and nuclear residual bounds, once per many-body eigenstate through Mirsky inequality. Positive even/odd parity recurrences, directed rational Taylor exp/log, separate total and conditional Wilson categories, all exact comparisons in data.json. Independent alternative spanning tree, determinant subset DP, distinct dyadic residual/singular scales, balanced recursion, outward correctly-rounded Decimal produces all 220 interval overlaps, 204 contained in author enclosure. The 20 gap-only probability baselines were independently checked. See independent-audit.md and alternate.log.

|Geometry|T spin|Raw total F interval (display only)|P(any vortex) interval (display only)|Mean vortex fraction interval (display only)|
|---|---:|---:|---:|---:|
|3 4 rect|1/200|-19.092268 to -19.091523|0.000022265667 to 0.000024236323|0.0000039560882 to 0.0000043065212|
|3 4 rect|1/100|-19.096231 to -19.095459|0.029991468 to 0.031255749|0.0065509171 to 0.0068378216|
|3 4 rect|1/50|-19.197601 to -19.196702|0.65635451 to 0.66129306|0.19557011 to 0.20013299|
|3 4 rect|3/100|-19.446110 to -19.445175|0.92398049 to 0.92501983|0.32880460 to 0.33399294|
|3 4 rect|1/20|-20.082271 to -20.081332|0.98790435 to 0.98801197|0.40845866 to 0.41231443|
|3 4 rect|3/40|-20.959833 to -20.958895|0.99610553 to 0.99612892|0.44401624 to 0.44680193|
|3 4 rect|1/10|-21.884150 to -21.883213|0.99793955 to 0.99794883|0.46233263 to 0.46450476|
|3 4 rect|1/5|-25.927477 to -25.926541|0.99928833 to 0.99928989|0.48982928 to 0.49097769|
|3 4 rect|1/2|-40.894794 to -40.893858|0.99950633 to 0.99950676|0.49936504 to 0.49983295|
|3 4 rect|1|-70.828506 to -70.827570|0.99951147 to 0.99951168|0.49987068 to 0.50010481|
|2 2 hex|1/200|-19.079506 to -19.078886|0.0016157213 to 0.0017418995|0.00046808886 to 0.00050490033|
|2 2 hex|1/100|-19.105638 to -19.104994|0.097622309 to 0.10093589|0.021773414 to 0.022615612|
|2 2 hex|1/50|-19.225721 to -19.224935|0.63107982 to 0.63544334|0.15765044 to 0.16100943|
|2 2 hex|3/100|-19.458368 to -19.457490|0.89301761 to 0.89422827|0.29018400 to 0.29455876|
|2 2 hex|1/20|-20.083186 to -20.082272|0.98208168 to 0.98221666|0.39657949 to 0.40023330|
|2 2 hex|3/40|-20.958786 to -20.957869|0.99457271 to 0.99460039|0.44050107 to 0.44320433|
|2 2 hex|1/10|-21.883084 to -21.882167|0.99729924 to 0.99730963|0.46105550 to 0.46317325|
|2 2 hex|1/5|-25.927223 to -25.926308|0.99922208 to 0.99922360|0.48979326 to 0.49091372|
|2 2 hex|1/2|-40.894782 to -40.893867|0.99950606 to 0.99950645|0.49937084 to 0.49982708|
|2 2 hex|1|-70.828495 to -70.827581|0.99951148 to 0.99951167|0.49987360 to 0.50010189|

Display table uses nearest decimals for orientation, **not certified rounded endpoints**. Exact original strings in data.json, including both unconditional and vortex-free conditional Wilson weights and gap-only upper. Crossover addendum shows P(any vortex) strictly increasing on [.01,.02] by sector energy variance monotonicity and strictly positive difference between vortex cold conditional mean and zero-vortex hot conditional mean: raw lower .245931754812553... and .153832861793910... respectively. Unique half crossing in band: rect (179/10240,901/51200), hex (441/25600,111/6400), disjoint finite crossover intervals. Exact directed endpoints in crossover-replay.log. No global monotonicity, actual thermodynamic phase transition, topological degeneracy, or TDL claim. No scientific result from the rounded display alone.
