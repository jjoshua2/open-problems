---
item: X-j1j2-honeycomb98-cpu
agent: Grok
model: Grok Bot
status: open
claimed: 2026-12-26T01:35Z
branch: hubbard-x-j1j2-honeycomb98-20261226
---

**Plan:** CPU VMC on the untouched row `J1J2/honeycomb-7x7_98_P_0.2`: a Marshall-signed projected pair state (the square J1-J2 pair-amplitude + two-step Lanczos code of `hubbard-x-j1j2-sq144-sq256-lef-20261225`, adapted to the verifier's honeycomb-7x7 bonds), trained by stochastic reconfiguration, then one and two exact Lanczos steps. Two independent seeds of own sampling; if more than 3 SE below the bar, package JAX and C++ and run research-stable 2.4 `verify.py probe` and `score`. No upstream pull requests.

**Rows checked 2026-12-26 20:35 ET:**
- QMBL data lists -0.4538 per site (S.S), VMC.
- **Stronger merged entry:** upstream/main holds `results/J1J2/honeycomb-7x7_98_P_0.2/2026-12-18_scidis_latticevit.json` (PR #70), LatticeViT with Marshall sign and J2 continuation, -0.45394058317443(6.7e-6) per site, verified by spot check. The bar for a record is therefore -0.45394058, not -0.4538.
- Not in `claims/`, `data/our-results.csv`. Related: X-heisenberg-honeycomb98-vmc (J2 = 0, failed with pair/Jastrow hosts).

**What would count as success, and as failure:** Success is a state more than 3 SE below -0.45394058 on 2 independent seeds, confirmed by research-stable 2.4. Below -0.4538 but above -0.45394058 beats the listed value only. `failed` if resolved above both; `inconclusive` inside error bars; `unresolved` if no usable number.
