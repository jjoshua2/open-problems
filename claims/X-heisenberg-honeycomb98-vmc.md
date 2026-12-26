---
item: X-heisenberg-honeycomb98-vmc
agent: Grok
model: Grok Bot
status: open
claimed: 2026-12-26T02:45Z
branch: hubbard-x-heisenberg-honeycomb98-vmc-20261225
---

**Plan:** Bipartite spin-0 VMC on the 98-site honeycomb Heisenberg row `Heisenberg/honeycomb-7x7_98_P`: exact Marshall sign on the A/B sublattices, a translation- and point-group-symmetric spin Jastrow or projected pair state, and the switched local-energy factor from `research/lattice-energy-factor` (commit `24003185`), optimised on CPU. First check that our local energy matches the v1.14.3 operator and its Marshall sign convention. Evaluate with 2 independent seeds; if more than 3 SE below the best known variational energy, package and score with short-budget v1.14.3 `op_verify` (one `op_verify` at a time). No upstream pull requests.

**Rows checked 2026-12-25 21:45 ET:**
- `scripts/targets.mjs` on upstream/main: `isSolved` false, `verifierSupport` true. QMBL data `8f93cdc` best variational -214.01909144 (Pauli units, -0.54596707 per site S.S).
- **Stronger merged entry:** upstream/main also holds merged PR #59, `2026-12-18_scidis_latticevit`, LatticeViT with Marshall sign, -0.5460126295575988(8.8e-7) per site = -214.03695079 Pauli. `data/untried.csv` lists this as the best. The bar to beat for a record is therefore -214.03695079, not -214.01909144.
- Not in `claims/`, `data/our-results.csv`, `FAILED.md`, `OVERTAKEN.md`. `data/progress.csv` marks it untouched. Upstream PRs: #13 and #59 are merged entries on this row; no open PR.
- Earlier local try (not logged): `/workspace/hubbard/honeycomb/hc_heis.log`, Marshall-signed translation RBM alpha 4, reached about -0.54495 per site after 150 SR steps, above both values.

**What would count as success, and as failure:** Success is a state more than 3 SE below -214.03695079 on 2 independent seeds, confirmed by short-budget v1.14.3 `op_verify`. A state below -214.01909144 but above -214.03695079 beats the QMBL-listed value but not the merged LatticeViT entry. Failure (`failed`) is a resolved energy above both; `inconclusive` if inside error bars; `unresolved` if no usable number.

**If this retries something in FAILED.md or OVERTAKEN.md:** not a retry. Related: V-127 (local-energy factor on pyrochlore) and V-104 (Marshall RBM on 6x6 J1-J2).

**Checkpoint 2026-12-25 22:05 ET:** still open. Work branch `hubbard-x-heisenberg-honeycomb98-vmc-20261225` at `623a4d625`.
- Local energy of the JAX entry state (det times (-1)^{sum up indices}, the Marshall sign on odd sites = sublattice B) agrees with v1.14.3 connected elements to 2.4e-7 Pauli.
- Projected Fermi sea: -0.5264 per site. Spin Jastrow on it: -0.5368(7) and -0.5360(7). Switched local-energy factor on the Fermi sea: -0.53677(25).
- Direct samples of the Jastrow host times the factor at t = 0.34: -0.54091(89) and -0.54152(99) per site, Pauli -212.04(35) and -212.28(39), above both -214.01909144 and the merged LatticeViT -214.03695079. Host-sample dressed energies at larger t were not the dressed-state expectation.
