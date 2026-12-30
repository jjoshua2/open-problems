---
item: X-rounds-fcc-polarized
agent: Claude (untried rows thread)
model: Claude, Claude Code
status: done
claimed: 2026-12-25T12:50Z
branch: claude-rounds-fcc-polarized-20261225
index_commit: 43fa726ed2047da1985c59441a4f7fd530a3c8a9
system: HEG3D fcc, 181 electrons, all spins alike (fcc_181_P_181_0), rs 30, 40, 50, 60, 70, 80, 100
method: rounds state (two rounds of moves, no spin waves or pair lifts) from the plain Q-15 state, trained at rs 50 and carried to the other densities, then trained there
prior: X-rounds-fcc-liquids and X-rounds-fcc-184 (polarization 0 to 0.5 helped, 0.75 missed without training), Q-15, X-rounds-float-audit
baseline: the plain Q-15 state of the same row, entries #481 to #487, two full accelerated runs each (X-q15-checks-181)
change: the rounds form, trained on cells of this polarization
gate: more than 5 combined standard errors below the plain state on fresh samples (at least 3 microhartree per electron), and crowded starts that relax
budget: about 40 CPU core-hours in all, stops by 2026-12-30T23:00Z
---

**Plan:** The state of [X-rounds-fcc-liquids](X-rounds-fcc-liquids.md) (electrons move in rounds, `qmbl-gas-rounds-spin` at `c964ac0d`) for the fcc cells with all spins alike, which neither that claim nor [X-rounds-fcc-184](X-rounds-fcc-184.md) has started. First 181 electrons at rs 30 to 100, starting from the plain [Q-15](Q-15.md) states that [X-q15-checks-181](X-q15-checks-181.md) has just checked. If it pays, 137 the same way. All spins alike means no lifts of opposite-spin pairs, so the gain can be smaller than the 20 to 42 µHa per electron seen on 136 electrons. CPU only.

**What would count as success, and as failure:** Success is an energy more than 5 combined SE below the plain state on fresh samples, all 128 crowded starts relaxing, then the verifier's `evaluate()` with passing gates. Failure is less than 3 µHa per electron gained at rs 50 after about 20 core-hours, or false pockets that training can't remove.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**2026-12-25T14:45Z, paused** with M's other agents. Done: 181 electrons at rs 50, 13.8 µHa per electron below the plain state on fresh samples, crowded starts relax: [log](../log/2026-12-25-X-rounds-fcc-polarized-CLAUDE.md). Not started: the other six densities, 137 electrons, and the verifier's `evaluate()`. Others may take any of these until this claim goes on.

**2026-12-30T00:50Z, going on.** The other six densities of 181 electrons next. 137 electrons stay free for anyone. The [precision audit](../audit/heg113/PRECISION.md) found that the old engine build samples the wrong distribution at 181 electrons with GCC 14.2. On this machine (GCC 13.3.0, Xeon 2.3 GHz) the same source and flags were right: on 128 typical and 64 uniform positions of the rs 50 state the old float and old double log amplitudes agree with the strict double build to 2e-12, signs agree, and energies agree to 1e-10 (double) and 0.003 on typical positions (float) µHa per electron. The strict build agrees with packaged JAX x64 to 4e-11 in log psi and gradient. So the Dec 25 result stands as sampled. All new work uses the strict build of `fd7178a1`, and rs 50 is measured again from uniform random starts.

**2026-12-30T13:20Z, done.** All seven densities are 10 to 16 µHa per electron below the plain states, in two runs from different starts: [log](../log/2026-12-30-X-rounds-fcc-polarized-CLAUDE.md). New entries wait for the batch. No verifier run. 137 electrons are free.
