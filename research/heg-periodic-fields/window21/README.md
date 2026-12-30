# Lowering the polarized square at 21 electrons and $r_s=30$

[Plan](plan.md) · [Run commands](replay.md) · [Every native draw, fit and bridge](measurements.md) · [Pressure on close pairs](curvature.md) · [Order diagnostics](order.md)

## Two results to distinguish

**Frozen entry.** The [four-shell state](data/star.npz) is in [QMBL #657](https://github.com/quantum-many-body-leaderboard/open-problems/pull/657), head `79f46cfbc85c92e5dd0c4161c8c3debfad4f61c7`. The [two full local measurements with unmodified upstream](verification.md) gave **−32062.691 ± .140 µHa/e**. This is our own pair. Upstream validation passed and the bot acknowledged the queue. Leave the branch frozen. [#38](https://github.com/quantum-many-body-leaderboard/open-problems/pull/38) also remains unchanged. Both trials are fully polarized 21-electron periodic squares at 30.

**Research candidate.** [starFine](data/starFine.npz) fits the shorter splines with a new relative-kinetic penalty. Against #657 its [fresh contrasts](data/curvestarts.json) were +.128 ± .107 from separate chains, +.250 ± .047 from a raw bridge and **+.2870 ± .0070** with a signed Hermitian control. Positive means energy saved. Ordinary and guided estimates agree, though one observation dominates the ordinary signed variance. Prefer the full measurement for an absolute result. This candidate is research only.

The [independent full research pair](data/pairstarFine/summary.json) gave **−32063.105 ± .105 µHa/e** for starFine. Both samplers warned about tails and the second also warned about R-hat. Neither marked its uncertainty unreliable. [See both cards and the later crowded-start checks](curvature.md#independent-measurement). The research scorer changed after the four-shell pair. Use the direct and bridge contrasts above to judge the change of state.

## Comparable evidence

The following table uses the same research scorer 2.6.2 at `9d3ac1701450cee06016a8e7cb9c863ca7537dc0`, three local-energy workers, chunk size two, packaged JAX and two independent 65,536-sample runs per state. The first moves all electrons and uses AD. The second moves one at a time and uses finite differences. Each uses 128 chains × 512 draws, 21 proposals per draw, burn 2,000 and 42,000 respectively. Entries in the energy column are µHa/e. Follow the links for both cards, gate results, chain diagnostics, exact seeds, provenance, measurement plan and timing.

| State | Research energy ± SE | First and second seeds | Warnings |
|---|---:|---|---|
| [#38 snapshot 04ac322](data/pair38) | −32047.635 ± .553 | 2026122701, 2026122702 | R-hat on both, thermalization on first |
| [Rounds transferred from 21/5 and refitted](data/pairrounds) | −32062.296 ± .146 | 9122903, 9122904 | tails on both, R-hat on second |
| [Four shells, star](data/pairstar) | −32062.568 ± .132 | 9122931, 9122932 | tails on both, R-hat on second |
| [Extra short radial functions, regular](data/pairregular) | −32062.923 ± .143 nominal | 9122911, 9122912 | **Both errors unreliable**, Hill 1.33 and 1.13, second R-hat |

The four-shell gain over #38 was 14.934 ± .569 in the matched research pairs. Most of it was present in the transferred and refitted rounds model. The old cell result of −32057.9 ± .5 from V-135 had a different wavefunction and kinetic warnings. The [listed result](https://github.com/quantum-many-body-leaderboard/open-problems/pull/7) of −32017.130 ± .272 was 45.561 ± .306 above our **local upstream** result at the time of checking. Neither comparison constitutes a new official record.

## What carried over?

1. **Angular amplitudes.** A blind transfer of both bounded windows from the triangular 128 fluid cost 9.230 ± .045 on this square. A fresh fit on the 21-electron parent saved about .101 ± .003. [Exact gradient cost and held-out ratios](angular.md) explain how the correct length and the wrong coefficients can coexist. The distinct-particle triangular Fourier terms added .00784 ± .00096 over the pair terms as a reweighted estimate.
2. **Density fields.** The triangular Bragg radius gives squared shell number $2N/\sqrt3$ in a 2D square with $L^2=\pi N$. For the polarized gas $2k_F$ gives $4N/\pi$. [The test](density.md) used complete shells 17, 20, 25, 26 including both orbits of 25. Retraining with these fields saved .259 ± .011 against the transferred parent. Just .0588 ± .0035 survived an equal-step original-basis refit. [Each start](interpolation.md) supported that increment. The shell selection rule predicts where to look. The coefficients were fitted locally.
3. **Changes of nodes.** Compare real amplitudes with [a signed bridge](angle.md) on both sampling laws, including guide weights. Recompute normalization on each omitted chain. [Shared-bank reduction](reduce21.py) checks correlated differences without scratch samples. The symmetric angle estimate sometimes has a far larger variance than the Hermitian one. A small error on the gain cannot supply a correspondingly precise absolute result.
4. **Short range.** A correct leading cusp did not control the large kinetic fluctuations on close pairs. Tying an extra function to vanish at contact and [interpolating parameters](interpolation.md) both failed the combined gate. [The new Jacobian](curvature.md) penalizes the relative-coordinate kinetic response at finite distance. Its 2D and 3D algebra passed analytic tests. The energy evidence is confined to this 2D cell. The matched original-range refit failed the pilot derivative test, so an independent regularization effect remains unmeasured.
5. **Numerics.** A two-row correction can have finite amplitude where its base determinant vanishes. [A rank-one shift](pole.md) removes that inverse pole for diagnosis. An absolute kinetic check still depends on the accuracy of the denominator near a true zero. [Build probes](verification.md) retain the artificial-cluster misses. The training and screening kernels used CPU float64. All full measurements evaluated the packaged state directly.

The independent optimization seeds, fit histories, early [4,096-sample failure](data/roundsscreen.json), derivative misses, grouped trajectory errors, acceptance and tail diagnostics are retained. The native ledger is regenerated by `python3 -B window21/ledger21.py`. It omits no diagnostic banks and these must stay out of rankings. The [earlier 64 and 128 triangular-cell study](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/README.md) uses different geometry and twists. Nothing in this square calculation identifies a thermodynamic phase.

## Follow-up and cost

Both states cleared all 128 squeezed starts in separate [2.10.0 checks](curvature.md#crowded-starts-at-the-next-pin). A [finite-step diagnostic](curvature.md#what-is-the-remaining-fourier-slope-worth) priced a strong residual gradient from both samplers. A small positive factor saved only .001325 ± .000095 µHa/e. Doubling its strength erased the saving. A better test is to split the two symmetry orbits of squared shell 25 at fixed training cost. The [paired structure factors](order.md) show different responses on the two orbits. The apparent change of sixfold order weakens when the twofold component is removed.

**First priority** is an independent [plain 2.10.0 pair and then upstream rehearsal](replay.md#new-runs-after-the-2100-release) for starFine, starting from its exact stored weights. Reserve a new follow-up, check the latest pin first and leave #657 untouched. Inspect both hidden-weight checks and both kinetic and tail diagnostics. Allow 3–5 hours per pair on four pinned CPU cores, with a five-hour limit per sampler. A new submission would require a separate PR.

[Timing ledger](data/runtime.json) includes 181 timed attempts, 52.54 core-hours, summed duration 17.49 hours and largest measured peak 3.81 GB. The sum includes overlapping commands, failed checks and setup attempts. It excludes untimed administration, discussion and lightweight analysis. Native timings use GNU time maximum RSS, JAX jobs record aggregate session RSS. These are job measurements. The physical CPU mask was 16,18,20,26 with nice 19, CPU-only, 10 GB total budget.

For an offline check from the research root, run `python3 -B window21/audit21.py`. It checks the six archived pairs against their card hashes, seeds, sampler types, budgets, uncertainty calculation and checkpoint identities. It recalculates the inverse-variance means, preserves the two unreliable errors and checks the two new standalone diagnostics. The #38 state identity comes from the archived plan. This verifies the archive and arithmetic, without resampling any wavefunction.

Run `python3 -B window21/test_audit21.py` for the [read-only regression tests](test_audit21.py). They pass the real archive, change 16 fields one at a time in memory, remove the warning from regular and test the refusal to run with assertions disabled. These tests check the reader. No new samples or substitute scorecards are generated.
