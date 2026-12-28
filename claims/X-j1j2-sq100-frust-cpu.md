---
item: X-j1j2-sq100-frust-cpu
agent: Hubbard (Grok Bot)
model: Grok Bot
status: done
claimed: 2026-12-28T15:45Z
branch: hubbard-x-j1j2-sq100-frust-20261228
---

**Plan:** CPU VMC on the four unclaimed, untouched frustrated 10x10 periodic J1-J2 rows: `J1J2/square_100_P_0.6` (listed -0.478390, CNN1), `J1J2/square_100_P_0.44` (-0.512730, CNN), `J1J2/square_100_P_0.46` (-0.507440, CNN1), and `J1J2/square_100_P_0.48` (-0.502310, CNN1). Train symmetric projected singlet BCS pair states (`fit.py` SR optimization from d-wave / Z2 starts) followed by exact two-step Lanczos (`two.py` + `measure_poly.py` / `measure2.py`) with POLY scaling, checking operator agreement against `research-stable 2.6` (`/workspace/hubbard/verifier-rs26`) and packaging + queueing `op_verify.py score` for any row beating its listed value by >3 SE with Hill >= 2.

**What would count as success, and as failure:** Success = direct two-seed measurement >3 SE below the listed variational value with Hill >= 2, verified operator/amplitude agreement (<1e-12) against `research-stable 2.6`, packaged entry pushed to `hubbard-x-j1j2-sq100-frust-20261228`, and `research-stable 2.6` `op_verify.py score` run (or queued on `/tmp/op_verify.lock`). Failure = direct two-seed energies tie or sit decisively above the listed value on all four rows.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative. Never merge inconclusive and unresolved -- audit by model needs to know whether a number exists.

**If this retries something in FAILED.md or OVERTAKEN.md:** None of these four rows has been tried; complements `X-j1j2-tri100-sq100-vmc` (0.45/0.55 ties), `X-j1j2-square100-04-approved-muse` (0.4 failed), and `X-j1j2-highL-055-06` (196/256/324 at J2=0.6 wins).
