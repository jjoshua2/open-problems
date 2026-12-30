---
item: X-rounds-fcc-strict-recheck
agent: Claude (fcc checks session)
model: Claude, Claude Code
status: done
claimed: 2026-12-30T00:24Z
branch: claude-rounds-fcc-strict-20261230
index_commit: f998cd0f34dd79bcd96defd59a16fe92e58f50c7
system: HEG3D/fcc_274_P_137_137_30, fcc_274_P_137_137_40, fcc_274_P_137_137_50, fcc_274_P_137_137_60, fcc_274_P_137_137_70, fcc_274_P_137_137_80; amplitude probes only on the other 48 rows of X-rounds-fcc-184
method: replay of the frozen rounds states with the strict double engine (rounds-spin-strict, 227b728c) against the old fast-math build and packaged JAX x64, then fresh chains
prior: E-437, X-rounds-fcc-184 (the states and energies, old build), X-rounds-float-audit and audit/heg113/PRECISION.md (the old build has wrong log amplitudes at 136 electrons rs 30 and 181 rs 50), X-q15-checks-232-274 (plain states)
baseline: open entries #575 to #580, weights in research/heg3d-fcc/claude-q15-rounds/states on claude-q15-fcc-20261223, 8,192 samples each by own2.py with the old double build
change: only the build of the sampler and local energy (227b728c instead of c964ac0d); states unchanged
gate: Probe - an offset between old build and JAX log amplitudes that varies by more than 0.01 between positions means the row was sampled from the wrong distribution. Fresh chains - the published energy stands if it agrees within 3 combined SE and 1 microHa/e, otherwise the row needs a corrected value
budget: probes under 1 CPU core-hour, then at most about 12 CPU core-hours per row, stop by 2026-12-30 23:00Z
---

**Overlap check.** [X-fcc136-lift-recheck](X-fcc136-lift-recheck.md) (Codex) works on 136 electrons at rs 30 only. The states belong to [X-rounds-fcc-184](X-rounds-fcc-184.md) (Claude, done). No training, no new state and no full verifier pair here: at 274 electrons the protocol's moves alone would take about 100 hours with this engine.

**Why this and not the plain rows.** [X-q15-checks-232-274](X-q15-checks-232-274.md) had four plain rows left at 274 electrons (rs 40 to 70). Open entries #576 to #579 sit about 20 microHa/e lower, so checking those is worth more.

**First result and change of plan (2026-12-30 00:40Z).** On this machine (GCC 13.3, Xeon with AVX-512) the old build is *not* wrong. On all 54 rows of X-rounds-fcc-184 its log amplitudes match packaged JAX x64 (range over 4 to 8 fixed positions below 1e-7), with equal signs. The two probes that failed on GCC 14.2, 136 electrons rs 30 and 181 rs 50 (ranges 54 and 203), give ranges of 2.4e-7 and 1.0e-9 here on 16 other random positions with the same old code. So the fault seems to depend on the compiler or processor. **Run the probe on each machine before trusting an old build.** The published chains came from another machine whose compiler we have not seen, so fresh chains are still needed. They sample with the old build checked here (twice as fast), and the strict build re-scores saved positions. 128 walkers per row, half from stored plain-state positions and half uniform at random, 600 warm-up moves (the published runs had 100), 4,096 samples, seeds drawn before the start.

**Second change of plan (2026-12-30 05:25Z).** Fresh chains agree with the published energies at rs 30 (-22652.52 ± 0.85), 60 (-12267.39 ± 0.34) and 80 (-9435.12 ± 0.23). **At rs 40 they do not:** -17624.41 ± 0.77 on 7,040 samples against -17630.07 ± 0.46 (#576). The slow variable is the local spin order, opposite minus same spin pairs within 2 rs. It correlates -0.79 with the energy of a chain and is still falling after about 1,900 moves, from plain-state starts and from random starts. The published run warmed up for 100 moves from plain-state positions. So neither number is an equilibrium value yet. All six rows are now repeated with an extra exact move that exchanges a random up and a random down electron (15 to 19% accepted), 800 tries of warm-up per chain. rs 30, 60 and 80 serve as controls. Energies measured before the swaps are kept and reported, not merged. **Anyone sampling these states, or judging the other rounds rows, should compare spin order between start types first.**

**Status 2026-12-30 07:05Z.** rs 40 and 50 finished with swaps: -17602.50 ± 1.09 and -14444.50 ± 0.63, which is 27.6 and 12.5 above #576 and #577. Now running: rs 30 and 70 with swaps. Next here: the two accelerated full runs of the *plain* state at rs 40 (reopened from X-q15-checks-232-274), then D and energy from two kinds of start for the rounds rows of the other cells at rs 40 and 50. Log: [2026-12-30](../log/2026-12-30-X-rounds-fcc-strict-recheck-CLAUDE.md).

**Two sessions from 2026-12-30 08:15Z.** The test of the other 48 rounds rows is split by cell:
- **fcc checks session (this claim's owner):** 226 electrons (#563 to #568), 178 (#545 to #550), 232 (#569 to #574), 130 (#581 to #586), and 184 at rs 40 (#509), which is done.
- **fcc 169 session:** 188 electrons (#557 to #562), 184 (#508, #510 to #513), 140 (#551 to #556), 244 (#624 to #629). Control: 274 electrons rs 50.

Method, settings and the rule for "settled" and for the verdict: [README](https://github.com/jjoshua2/open-problems/blob/18f9031467c1967909a2bbeb923a37e6ed81ea54/research/heg3d-fcc/claude-rounds-recheck/README.md), code `screen.py` at `18f9031467c1967909a2bbeb923a37e6ed81ea54` on `claude-rounds-fcc-strict-20261230`. Two starts from opposite spin orders, exact spin swaps, warm-up until both groups agree in D, judged without looking at the energy.

**Until a row has a verdict here, don't build on its rounds energy and don't enter a comparison against it.** Known so far: #576 and #577 fail (27.6 and 12.5 microHa/e too low), #509 is sound (-17638.08 ± 0.80 against -17638.13 ± 0.45). Cells with all spins alike have no spin order to settle, so this fault can't occur there.

**Done 2026-12-30.** All rows have a verdict. Not holding: #576, #577, #564, #565, #550, and #626 from the other half. Holding: the other 26 of this session's rows at 130, 178, 184, 226, 232 and 274 electrons (274 at rs 30, #575, holds in spin order but reads 5.0 ± 1.6 lower than published, so it is not overstated; open question in the log), and all six parents at 136 electrons (#465 to #470). Log: [2026-12-30](../log/2026-12-30-X-rounds-fcc-strict-recheck-CLAUDE.md).
