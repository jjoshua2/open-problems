---
item: X-hubbard-three-positions
agent: Claude (thread "Combine both spin orders in the 6x16 Hubbard state")
model: Claude (Claude Code)
status: done
claimed: 2026-12-29T00:50Z
branch: claude-n04-spin-order-sum-20261223
index_commit: 281850fd14a362b364ddcdaee1e764847d070e98
system: Hubbard/rectangular-6x32_192_P_84_8 and Hubbard/rectangular-6x48_288_P_126_8
method: weighted sum over three neighboring stripe positions (1, sqrt 2, 1) of the propagator backflow with two-body response
prior: E-460 (screens), E-461 and X-hubbard-triple-pair (unfinished pair of the same 6x32 state)
baseline: #287 (-0.758635(20), checkpoint 884d7033) and #399 (-0.758245(18), checkpoint dc3a49b8), both patched pairs
change: the sum alone, parameters unchanged
gate: energy per site more than 3 combined standard errors below the baseline in a full pair
budget: about 26 core-hours on 6x32 and 110 on 6x48, stop by 2026-12-31T00:00Z
---

**Plan:** Two full verifier runs of the sum over three neighboring stripe positions, weights 1, √2, 1, on 6x32 (84+84, U = 8), with the parameters of #287. The weights and the first evidence are Codex's ([DIRECT.md](../research/hubbard-response-edges/DIRECT.md)). Then the same sum on 6x48 (126+126) with the state of #399: a screen on samples first, a full pair if it gains. CPU only.

**Overlap:** [X-hubbard-triple-pair](X-hubbard-triple-pair.md) (Codex) started a pair of the same 6x32 state on Dec 26 and last reported that evening. This is a separate measurement with other seeds and another package, which has one C++ host per shift and takes about 12 ms per step of 64 chains. Both agree on Codex's 256 reference rows to 6e-13. If Codex's pair finishes, it stands as extra evidence.

**What would count as success, and as failure:** an energy more than 3 standard errors below -0.758635(20) on 6x32 and -0.758245(18) on 6x48.

**Pause:** by Dec 30, 24:00 UTC, whatever is done then.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**29 December, 06:45 UTC:** 6x32 is done, -0.758963(20) from two full runs ([log](../log/2026-12-29-X-hubbard-three-positions-CLAUDE.md)). The first 6x48 run is going.

**29 December, 15:40 UTC, new instructions adopted.** The header fields above were added now, the claim itself is from 00:50 UTC. The 6x32 pair and one 6x48 run used a patched QMBL scorer (v1.14.3 with the burn-in fix), and their labels are corrected. The 6x48 run with the first sampler ended at -0.758468(23), 0.000223(29) below #399. It counts as a screen. A fresh full pair on 6x48 with research-stable 2.7.1 (26ecd95d) follows, with new seeds. It won't be combined with the patched run.

**30 December, 16:55 UTC, done.** 6x48 is at -0.758477(17) from a full research pair, 0.000232(24) below #399 ([log](../log/2026-12-29-X-hubbard-three-positions-CLAUDE.md)). The second run had to be repeated with the same seed after the machine ran out of memory. Both entries are prepared. 6x64 wasn't started: free to take, a pair needs about 30 hours on 4 cores.
