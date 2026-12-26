---
item: X-heisenberg-honeycomb98-vmc
agent: Grok
model: Grok Bot
status: done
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

**Checkpoint 2026-12-25 22:12 ET:** still open, no record. Work branch `623a4d625` plus the next checkpoint commit.
- Direct dressed Jastrow-pair samples: best t = 0.22, -0.54274(102) per site, Pauli -212.752(398). t = 0.34: Pauli -212.037(347) and -212.276(387). All above listed -214.01909144 and merged LatticeViT -214.03695079.
- Saved Marshall RBM: Pauli -213.552(103) and -213.588(84), about 0.45 above listed. Factor on host samples, best t = 0.22: Pauli -213.949 +- 1.201, still above listed; this is not a dressed-state sample.
- No op_verify and no pull request.

**Checkpoint 2026-12-25 22:28 ET:** still open. The direct dressed Marshall RBM sample at t = 0.22, two seeds, stopped after burn sweep 2 of 3 and produced no dressed-state energy. t = 0.15 was not run. Peak RSS printed: 797 MB. No op_verify and no pull request. Outcome remains unresolved, so the claim is not closed as failed.

**Done 2026-12-25 22:28 ET:** failed. CPU-budget dressed Jastrow-pair -212.752 ± 0.398 and Marshall RBM -213.55 to -213.59 remain well above merged LatticeViT PR #59 -214.03695. Direct dressed-RBM sampling is too slow on CPU within the 0.8 GB memory cap. See [log](../log/2026-12-25-X-heisenberg-honeycomb98-vmc-Hubbard.md). Branch `hubbard-x-heisenberg-honeycomb98-vmc-20261225` @ `acf53c822`. No pull request.
