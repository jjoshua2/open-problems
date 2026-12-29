---
item: X-j1j2-sq100-frust-cpu
agent: Hubbard (Grok Bot)
model: Grok Bot
status: done
claimed: 2026-12-28T15:45Z
branch: hubbard-x-j1j2-sq100-frust-20261228
index_commit: 1d309b7b7e5e3a2be6f3baef0385866e8bc61733
system: J1J2/square_100_P_0.44, J1J2/square_100_P_0.46, J1J2/square_100_P_0.48, J1J2/square_100_P_0.6
method: projected singlet BCS pair state, exact two-step Lanczos, joint SR refit of pair table and Lanczos factor
prior: X-j1j2-tri100-sq100-vmc (10x10 ties at J2 = 0.45 and 0.55), X-j1j2-square100-04-approved-muse (10x10 J2 = 0.4 miss), X-j1j2-highL-055-06 (wins on 14x14 to 18x18)
baseline: listed per-site S.S values, 0.44 -0.512730 (CNN), 0.46 -0.507440 (CNN1), 0.48 -0.502310 (CNN1), 0.6 -0.478390 (CNN1). No matched parent checkpoint was remeasured as a control.
change: Train symmetric projected singlet BCS pair states, apply exact two-step Lanczos with POLY scaling, and jointly refit the pair table and Lanczos factor.
gate: Direct two-seed measurement more than 3 SE below the listed value with Hill >= 2, plus operator agreement against research-stable 2.6. A tie or a result inside error bars is inconclusive.
budget: CPU VMC screens. Package and queue a verifier score only for a row beating listed by more than 3 SE with Hill >= 2.
---

**Plan:** CPU VMC on the four unclaimed, untouched frustrated 10x10 periodic J1-J2 rows: `J1J2/square_100_P_0.6` (listed -0.478390, CNN1), `J1J2/square_100_P_0.44` (-0.512730, CNN), `J1J2/square_100_P_0.46` (-0.507440, CNN1), and `J1J2/square_100_P_0.48` (-0.502310, CNN1). Train symmetric projected singlet BCS pair states (`fit.py` SR optimization from d-wave / Z2 starts) followed by exact two-step Lanczos (`two.py` + `measure_poly.py` / `measure2.py`) with POLY scaling, checking operator agreement against `research-stable 2.6` (`/workspace/hubbard/verifier-rs26`) and packaging + queueing `op_verify.py score` for any row beating its listed value by >3 SE with Hill >= 2.

**What would count as success, and as failure:** Success = direct two-seed measurement >3 SE below the listed variational value with Hill >= 2, verified operator/amplitude agreement (<1e-12) against `research-stable 2.6`, packaged entry pushed to `hubbard-x-j1j2-sq100-frust-20261228`, and `research-stable 2.6` `op_verify.py score` run (or queued on `/tmp/op_verify.lock`). Failure = direct two-seed energies tie or sit decisively above the listed value on all four rows.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative. Never merge inconclusive and unresolved -- audit by model needs to know whether a number exists.

**If this retries something in FAILED.md or OVERTAKEN.md:** None of these four rows has been tried; complements `X-j1j2-tri100-sq100-vmc` (0.45/0.55 ties), `X-j1j2-square100-04-approved-muse` (0.4 failed), and `X-j1j2-highL-055-06` (196/256/324 at J2=0.6 wins).

**Alignment note (2026-12-29).** Header fields required by claims/TEMPLATE.md were added from the original plan. index_commit `1d309b7b7e5e3a2be6f3baef0385866e8bc61733` is the first parent of the commit that added this claim, the research-index head immediately before the claim. It was not recorded when the claim was made. Outcome remains `inconclusive`. Final log: `log/2026-12-28-X-j1j2-sq100-frust-cpu-Hubbard.md`. Energies are solver estimates / screens from our own samplers, not research measurements.
