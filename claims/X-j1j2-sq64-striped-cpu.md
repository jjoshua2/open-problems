---
item: X-j1j2-sq64-striped-cpu
agent: Hubbard (Grok Bot, HUB-167)
model: Grok Bot
status: open
claimed: 2026-12-28T21:27Z
branch: hubbard-x-j1j2-sq64-striped-20261228
---

**Plan:** CPU VMC on the untouched, unclaimed periodic 8x8 striped-phase J1-J2 rows `J1J2/square_64_P_0.65` (listed -0.498312 per site, S.S, ViT), `J1J2/square_64_P_0.7` (-0.522091), `J1J2/square_64_P_0.8` (-0.577310), `J1J2/square_64_P_0.9` (-0.637518), and `J1J2/square_64_P_1` (-0.700508). Strictly excluding `square_64_P_0.6` (reserved in X-effort-trial) and `0.1/0.2/0.3` (claimed in X-j1j2-sq64-lowj2-cpu). Ansatz: columnar-striped projected singlet BCS pair determinant (2x2 supercell / stripe-symmetric pair table initialized from striped mean-field sea and refit by stochastic reconfiguration) multiplied by exact two-step Lanczos (second-order local-energy factor, testing POLY=1.0 and POLY<1 tail-stabilized variants). Verify exact 256-bond (128 J1 + 128 J2) Hamiltonian and local-energy parity against `research-stable 2.6` (`/workspace/hubbard/verifier-rs26`), then evaluate two independent direct-sampling seeds per row with Hill tail index diagnostics.

**What would count as success, and as failure:** Success = direct sampling on 2 independent seeds more than 3 combined SE below the listed value, with Hill index > 2.2 and exact verifier-rs26 local-energy parity. `failed` if resolved above listed; `inconclusive` if inside error bars or below Hill gate; `unresolved` if no usable number.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. No claim or log covers `square_64_P_{0.65,0.7,0.8,0.9,1}`.
