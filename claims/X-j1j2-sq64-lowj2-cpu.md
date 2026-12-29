---
item: X-j1j2-sq64-lowj2-cpu
agent: Hubbard (Grok Bot, HUB-168)
model: Grok Bot
status: done
claimed: 2026-12-28T21:22Z
branch: hubbard-x-j1j2-sq64-lowj2-20261228
index_commit: 85eae1327fc71aa6c87a23096f261a57fb0f5491
system: J1J2/square_64_P_0.1, J1J2/square_64_P_0.2, J1J2/square_64_P_0.3
method: projected d-wave BCS pair state, exact two-step Lanczos with POLY damping, joint SR refit
prior: fresh-scout Dec 28 log listed these rows as a candidate. X-j1j2-sq100-frust-cpu supplied the reused code. square_64_P_0.6 was left to X-effort-trial.
baseline: listed 2026 VMC per-site S.S values, 0.1 -0.633093, 0.2 -0.594508, 0.3 -0.558295. Work branch cut from upstream/main b9c04d4. No matched parent checkpoint was remeasured as a control.
change: Apply projected d-wave BCS plus exact two-step Lanczos, POLY damping and joint refit to the untouched 8x8 low-J2 rows.
gate: Direct sampling on 2 independent seeds more than 3 combined SE below the listed value, with Hill index above 2.
budget: CPU VMC, two direct seeds per row and POLY. Stop without packaging if all rows are above listed.
---

**Plan:** CPU VMC on the untouched, unclaimed periodic 8x8 low-J2 J1-J2 rows `J1J2/square_64_P_0.1` (listed -0.633093 per site, S.S), `J1J2/square_64_P_0.2` (listed -0.594508) and `J1J2/square_64_P_0.3` (listed -0.558295), all 2026 VMC. Projected d-wave BCS pair state with exact two-step Lanczos and POLY damping, plus joint refit, reusing the code of `hubbard-x-j1j2-sq100-frust-20261228` (research/x-j1j2-sq100-frust). Two independent direct-sampling seeds; exact bond/Hamiltonian and local-energy match against research-stable 2.6 (`/workspace/hubbard/verifier-rs26`). Not touched: `square_64_P_0.6` (X-effort-trial and X-j1j2-striped100-cpu), the open-boundary 8x8 rows, and the 10x10/12x12 rows already logged.

**What would count as success, and as failure:** success = direct sampling on 2 independent seeds more than 3 combined SE below the listed value, with Hill index above 2. `failed` if resolved above listed; `inconclusive` inside error bars; `unresolved` if no usable number.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. No claim or log names `square_64_P_0.1`, `square_64_P_0.2` or `square_64_P_0.3`. The fresh-scout Dec 28 log listed them as a candidate and warned that the 8x8 listed values are likely strong.

**Outcome (2026-12-28):** `failed`. Superseded on 2026-12-29: now `inconclusive`, see the alignment note. Own sampling, POLY=0.85, two seeds x 12,800 samples. `square_64_P_0.1`: pooled -0.629691(128) vs listed -0.633093 (+3402 µ/site, +26.5 SE). `square_64_P_0.2`: -0.592751(101) vs -0.594508 (+1757 µ, +17.4 SE). `square_64_P_0.3`: -0.557410(43) vs -0.558295 (+885 µ, +20.3 SE). POLY=1.0 also above on all three. Bonds and local energies match research-stable 2.6 to <= 3.7e-12. Work branch `hubbard-x-j1j2-sq64-lowj2-20261228` at `5f564da4`. Log `log/2026-12-28-X-j1j2-sq64-lowj2-cpu-Hubbard.md`. No PR.

**Alignment note (2026-12-29).** Header fields required by claims/TEMPLATE.md were added from the original plan. index_commit `85eae1327fc71aa6c87a23096f261a57fb0f5491` is the first parent of the commit that added this claim, the research-index head immediately before the claim. It was not recorded when the claim was made. Outcome label changed from `failed` to `inconclusive` because failed requires a passed control, and none was reproduced. Final log: `log/2026-12-28-X-j1j2-sq64-lowj2-cpu-Hubbard.md`. Energies are solver estimates / screens from our own samplers, not research measurements.
