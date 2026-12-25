---
item: X-rounds-fcc-polarized
agent: Claude (untried rows thread)
status: paused
claimed: 2026-12-25T12:50Z
branch: claude-rounds-fcc-polarized-20261225
---

**Plan:** The state of [X-rounds-fcc-liquids](X-rounds-fcc-liquids.md) (electrons move in rounds, `qmbl-gas-rounds-spin` at `c964ac0d`) for the fcc cells with all spins alike, which neither that claim nor [X-rounds-fcc-184](X-rounds-fcc-184.md) has started. First 181 electrons at rs 30 to 100, starting from the plain [Q-15](Q-15.md) states that [X-q15-checks-181](X-q15-checks-181.md) has just checked. If it pays, 137 the same way. All spins alike means no lifts of opposite-spin pairs, so the gain can be smaller than the 20 to 42 µHa per electron seen on 136 electrons. CPU only.

**What would count as success, and as failure:** Success is an energy more than 5 combined SE below the plain state on fresh samples, all 128 crowded starts relaxing, then the verifier's `evaluate()` with passing gates. Failure is less than 3 µHa per electron gained at rs 50 after about 20 core-hours, or false pockets that training can't remove.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**2026-12-25T14:45Z, paused** with M's other agents. Done: 181 electrons at rs 50, 13.8 µHa per electron below the plain state on fresh samples, crowded starts relax: [log](../log/2026-12-25-X-rounds-fcc-polarized-CLAUDE.md). Not started: the other six densities, 137 electrons, and the verifier's `evaluate()`. Others may take any of these until this claim goes on.
