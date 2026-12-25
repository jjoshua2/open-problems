# Certified thermodynamic-limit energy intervals

Last checked 2026-12-25 UTC. Thermodynamic ground-energy certificates are recorded separately from the [finite-instance registry](CERTIFIED_LOWER_BOUNDS.md), so infinite problems never inflate the finite-instance count. Lower bounds wait for [QMBL proposal #43](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/43); upper candidates are submitted according to §14.3–14.4, but none of these is an accepted exact ground state. Bounds are not extrapolated reference estimates.

| Actual QMBL TDL instance | Certified lower (per site) | Certified upper (per site) | Width (per site) | Listed extrapolated DMRG central | Official raw source blob |
|---|---:|---:|---:|---:|---|
| Holstein/chain_inf_f0.5_w1_g0.5 | −1496887727/2000000000 = −0.7484438635 | −7174376099/10000000000 = −0.7174376099 | 0.0310062536 | −0.71863 | babdaff406b59dc07ca50b1ea4516b3afba03e68 |
| Holstein/chain_inf_f0.5_w1_g1.5 | −1502491/1000000 = −1.502491 | −68993051/50000000 = −1.3798610200 | 0.12262998 | −1.41606 | 94c59267441136b637d87568c746ee5f707d4f2d |
| Holstein/chain_inf_f0.5_w1_g2 | −2198783/1000000 = −2.198783 | −2118060947/1000000000 = −2.1180609470 | 0.080722053 | −2.146283452 | 938fe870ad874f95548662c6b39d46d4c9b716e9 |

**All-phonon lower proof:** [exact sparse first-shell tail certificates and root audit](research/certified-holstein-tdl-lower-sparse). Upper proof: [infinite coherent Fermi sea / fixed-number block product trial certificates and root audit](research/certified-holstein-tdl-upper), submitted [QMBL #65](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/65). Two independent exact arithmetic paths and fresh clean review passed, entire oscillator Hilbert space retained for lower and trial-state truncations only for upper. Earlier weaker six-site/dimer candidates, source credits and negative tests preserved. These intervals are rigorous bounds on the mathematical benchmark, not claims of phase identification.

## Related LeftToSolve thermodynamic problem (separate benchmark)

Free energy of unpolarized 3D uniform electron gas at r_s=2, T=T_F: **[−0.821513, −0.694402] Ha/e**, [strict rank-tail determinant proof and audit](research/lts-thermal-rank-determinant), submitted [#348678](https://github.com/lefttosolve2/open-math-agents/pull/348678). This is a thermal free-energy enclosure, not a zero-temperature QMBL ground energy. Upstream mathematical review pending.
