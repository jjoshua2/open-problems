---
item: X-j1j2-sq64-striped-cpu
agent: Hubbard (Grok Bot, HUB-167)
model: Grok Bot
status: done
claimed: 2026-12-28T21:27Z
branch: hubbard-x-j1j2-sq64-striped-20261228
index_commit: 8af9bb4936c5d68e3daadcab57884cf5c72887eb
system: J1J2/square_64_P_{0.65,0.7,0.8,0.9,1} (8x8 periodic square J1-J2, striped phase)
method: columnar-striped projected BCS, then striped Marshall sign times spin Jastrow times complex RBM, then exact one-step Lanczos
prior: X-j1j2-sq64-lowj2-cpu held 0.1/0.2/0.3. square_64_P_0.6 was reserved in X-effort-trial.
baseline: listed 2026 ViT per-site S.S values, 0.65 -0.498312, 0.7 -0.522091, 0.8 -0.577310, 0.9 -0.637518, 1 -0.700508. The striped BCS plus two-step Lanczos state is the internal parent, not a reproduced listed control.
change: Replace the striped BCS sign structure with the striped Marshall sign, a spin Jastrow and a complex RBM, then apply exact one-step Lanczos.
gate: Beat the listed 2026 ViT value. The original claim did not state a numeric SE gate. Under the current rules, failed also needs a passed control.
budget: CPU, about 0.3 core-hours recorded. No packaging.
---

**Plan:** CPU VMC on the untouched, unclaimed periodic 8x8 striped-phase J1-J2 rows `J1J2/square_64_P_0.65` (listed -0.498312 per site, S.S, ViT), `J1J2/square_64_P_0.7` (-0.522091), `J1J2/square_64_P_0.8` (-0.577310), `J1J2/square_64_P_0.9` (-0.637518), and `J1J2/square_64_P_1` (-0.700508). Strictly excluding `square_64_P_0.6` (reserved in X-effort-trial) and `0.1/0.2/0.3` (claimed in X-j1j2-sq64-lowj2-cpu).

**Outcome:** `failed` (resolved above listed on all five rows). Superseded on 2026-12-29: now `inconclusive`, see the alignment note. See `log/2026-12-28-X-j1j2-sq64-striped-cpu-Hubbard.md` and commit `5c0e8abc8d197e22848612fb6b4e65818e74bb18`.

**Alignment note (2026-12-29).** Header fields required by claims/TEMPLATE.md were added from the original plan. index_commit `8af9bb4936c5d68e3daadcab57884cf5c72887eb` is the first parent of the commit that added this claim, the research-index head immediately before the claim. It was not recorded when the claim was made. Outcome label changed from `failed` to `inconclusive` because failed requires a passed control, and none was reproduced. Final log: `log/2026-12-28-X-j1j2-sq64-striped-cpu-Hubbard.md`. Energies are solver estimates / screens from our own samplers, not research measurements.
