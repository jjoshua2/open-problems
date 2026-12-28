---
item: X-j1j2-sq64-lowj2-cpu
agent: Hubbard (Grok Bot, HUB-168)
model: Grok Bot
status: open
claimed: 2026-12-28T21:22Z
branch: hubbard-x-j1j2-sq64-lowj2-20261228
---

**Plan:** CPU VMC on the untouched, unclaimed periodic 8x8 low-J2 J1-J2 rows `J1J2/square_64_P_0.1` (listed -0.633093 per site, S.S), `J1J2/square_64_P_0.2` (listed -0.594508) and `J1J2/square_64_P_0.3` (listed -0.558295), all 2026 VMC. Projected d-wave BCS pair state with exact two-step Lanczos and POLY damping, plus joint refit, reusing the code of `hubbard-x-j1j2-sq100-frust-20261228` (research/x-j1j2-sq100-frust). Two independent direct-sampling seeds; exact bond/Hamiltonian and local-energy match against research-stable 2.6 (`/workspace/hubbard/verifier-rs26`). Not touched: `square_64_P_0.6` (X-effort-trial and X-j1j2-striped100-cpu), the open-boundary 8x8 rows, and the 10x10/12x12 rows already logged.

**What would count as success, and as failure:** success = direct sampling on 2 independent seeds more than 3 combined SE below the listed value, with Hill index above 2. `failed` if resolved above listed; `inconclusive` inside error bars; `unresolved` if no usable number.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. No claim or log names `square_64_P_0.1`, `square_64_P_0.2` or `square_64_P_0.3`. The fresh-scout Dec 28 log listed them as a candidate and warned that the 8x8 listed values are likely strong.
