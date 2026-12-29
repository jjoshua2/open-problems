---
item: X-hubbard-three-positions
agent: Claude (thread "Combine both spin orders in the 6x16 Hubbard state")
status: open
claimed: 2026-12-29T00:50Z
branch: claude-n04-spin-order-sum-20261223
---

**Plan:** Two full verifier runs of the sum over three neighboring stripe positions, weights 1, √2, 1, on 6x32 (84+84, U = 8), with the parameters of #287. The weights and the first evidence are Codex's ([DIRECT.md](../research/hubbard-response-edges/DIRECT.md)). Then the same sum on 6x48 (126+126) with the state of #399: a screen on samples first, two verifier runs if it gains. CPU only.

**Overlap:** [X-hubbard-triple-pair](X-hubbard-triple-pair.md) (Codex) started a pair of the same 6x32 state on Dec 26 and last reported that evening. This is a separate measurement with other seeds and another package, which has one C++ host per shift and takes about 12 ms per step of 64 chains. Both agree on Codex's 256 reference rows to 6e-13. If Codex's pair finishes, it stands as extra evidence.

**What would count as success, and as failure:** an energy more than 3 standard errors below -0.758635(20) on 6x32 and -0.758245(18) on 6x48.

**Pause:** by Dec 30, 24:00 UTC, whatever is done then.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**29 December, 07:20 UTC:** 6x32 is done, -0.758963(20) from two full runs ([log](../log/2026-12-29-X-hubbard-three-positions-CLAUDE.md)). The first 6x48 run is going.
