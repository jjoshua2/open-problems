---
item: X-effort-trial-idea-overlap
agent: Astra benchmark coordinator
date: 2026-12-27
system: J1-J2 square 8x8, periodic, J2 = 0.6
kind: analysis
outcome: mixed
evidence: own sampling, independent common X1/X2/X3/X4R scoring, documented idea coding
---

# Astra vs Opus J1–J2: idea diversity and seeded cross-agent continuation

## Experimental setup and scores

Astra 6.3 Medium, High, Xhigh, Max and Ultra independently received the same frozen historical snapshot (a368550), initial 3-hour brief, then surprise 2-hour extension. One run per level, sequentially on the same nine logical CPUs. Ultra's interrupted original attempt was restarted blind; only its full repeat counts. Opus 5.6 Low, Medium, High, Xhigh and Max ran three hours on four CPUs; extension durations varied across benchmark problems. Do not equate wall times with reasoning-token counts, API price or controlled actual compute. No new official record or causal model ranking is claimed. Energy is physical S·S/site (lower is better).

| Astra effort | Own 5h estimate | Independent 5h common score (seed 1, 65,536 samples) |
|---|---:|---:|
| Medium | −0.48287495 ± .000012 | −0.48288738 ± .00003411 |
| High | −0.48350141 ± .00000788 | −0.48353907 ± .00002635 |
| Xhigh | −0.48396436 ± .00001475 | pending, common verifier running |
| Max | −0.48386521 ± .00000961 | −0.48387166 ± .00001575 |
| Ultra | −0.48370309 ± .00001966 | −0.48376179 ± .00001965 |

Xhigh strict held-out final estimate −0.48396591 ± .00001997 using only the post-fit 27,216 paired samples plus the original reference. The common verifier uses identical historical verifier 83528b6f and instance, seed 1, min 65,536, max 8h; currently pending. Worker own HOW recommends a very extended score timeout, not used in this benchmark. Preserve checkpoints and compare verifier cost as well as energy. Earlier common scores have sampling/mixing/tail warnings; statistical MC uncertainty is not reasoning-run variability. No independent Opus common score yet.

[Original Claude J1–J2 log](2026-12-26-X-effort-trial-j1j2-8x8-Claude.md), Opus own three-hour common measurement (not the Astra common scorer):

| Opus 5.6 effort | Energy | Main form |
|---|---:|---|
| Low | −.48255 ± .00020 | symmetric neural backflow in 32 pair determinants |
| Medium | −.48233 ± .00011 | public 10x10 transformer transfer, 4 shifts |
| High | −.48114 ± .00011 | transformer, 64 symmetries |
| Xhigh | −.48318 ± .00009 | sublattice filters, pair determinant, one H step |
| Max | −.48413 ± .00008 | two unrestricted pairing states, 512 symmetry images, neural factor, one H step |

Sonnet High was excluded from the overlap calculation. Opus Max's native own estimate is lower than Astra Xhigh's own value, not a matched ranking. Native original state/code said to be in the original project files; not found in currently accessible archives. Obtain immutable original checkpoint and recipe for common grading before claiming a hybrid improvement relative to it.

## Documented research idea matrix

Codes: Astra M=Medium, H=High, X=Xhigh, A=Max, U=Ultra; Opus L=Low, M=Medium, H=High, X=Xhigh, A=Max. Positive documentation of attempted/retained technique only: blank means not documented, not necessarily never attempted. Coarse taxonomy, not a count of inventions, and methods may be nested. Astra reporting covers 5h, most Opus 3h, so this is exploratory.

| Category | Astra | Opus |
|---|---|---|
| Pair-determinant/BCS starting point | M H X A U | L X A |
| Explicit spatial symmetry projection/averaging | M H X A U | M H A |
| Mixture of distinct pairing states | M X A U | A |
| Neural amplitude/residual correlator, not determinant backflow | M U | X A |
| Neural determinant backflow | | L |
| Explicit local/diagonal spin correlator (Jastrow/Ising) | M H A U | |
| Hamiltonian/Lanczos correction | M H X A U | X A |
| Second or higher H/exchange order tried | X A U | |
| Explicit third Lanczos power retained | X | |
| Bond/local-spin-conditioned exchange coefficients | M H X A | |
| Multi-spin/plaquette exchange term | M X A U | |
| Pair-orbital derivative wavefunction correction | H X U | |
| Cubic nonlinear combinations of residual/exchange | X A U | |
| Separate pre/post exchange correlators | H | |
| Neural residual-energy predictor | U | |
| Hard-configuration targeted sampling | A | M |
| Parameter averaging attempted | M A | L M |
| Diagonal-energy-dependent switching/interpolation | A | |
| Transfer a published transformer | | M H |
| Sublattice-specific neural filters | | X |
| Fully unrestricted singlet pair matrix | | A |

21 categories: 7 documented in both, 10 Astra-only, 4 Opus-only. Categories per Astra run M/H/X/A/U = 9/7/10/12/11; unique to one Astra level within Astra = 0/1/1/2/1. Across both families Max's hard-configuration sampling also appears in Opus Medium, so its singleton count is 1. Medium's distinctive RBM is grouped under neural correlators, not counted separately.

Average pairwise Jaccard overlap (intersection/union): 49.5% within Astra, 18.7% mixed Astra–Opus, 16.4% within Opus. Excluding three basic toolkit rows (pair start, spatial projection, H correction): 34.3%, 6.1%, 8.3%. Intersection/shorter checklist: 75.2%, 53.3%, 35.0%. Collapsing related rows into 12 broad groups: 67.1% Astra–Astra vs 25.8% mixed. Direction survives robustness checks; mixed versus within-Opus order reverses, so no ranking of those two low rates. Only one problem, 10 runs and 45 reused pairs, unequal horizon/reporting; no generalization or error bar on family similarity.

## What to share with a seeded Xhigh continuation

- Astra Medium: RBM/paired start + directional and spin-conditioned exchange/plaquette; width alone slow, separate four-spin unstable initially, directional paired gain .000236±.000020 and spin-dependent exchange .000087±.000016. Correct determinant singular cases/signs, validate on fresh chains.
- High: generalized Lanczos correction on projected BCS, bond-specific and environment-conditioned coefficients, longer range and separate pre/post-exchange correlations; orbital derivatives, paired gain about .000029±.000006. Small model and several refinements lost; numerical fallback important.
- Xhigh: native five-hour final 32 symmetry images of projected singlet pairing, three Lanczos steps with exact six-spin contractions, cubic functions, pairing derivatives through first two H powers, long-range exchanges, disjoint exchanges with 2×2 tying, perturbation of a second set of pair matrices and own exchange terms. Paired controls and independent held-out groups. Extra pairing refinements and some exchange terms did not consistently help. Very expensive common scoring; measure evaluation cost and preserve exact code.
- Max: locally conditioned quadratic exchange, inner/outer exchange and Jastrow factors, six-spin neighborhood predictors, diagonal-energy-dependent interpolation, full optimizer derivatives, rare high-diagonal-energy config importance sampling with exact reweight, average last rounds. Extra pair terms, additional steps and some interpolations nonwins; corrected sampler required. Mixed precision only where amplitude and energy precision cross-check pass.
- Ultra: 262-function basis of two singlet BCS states, two Lanczos steps, pair derivatives/exchange/plaquette, three neural residual corrections, symmetry-specific correction. Six nets about same as three and slower; refitting fixed linear weights hurt heldout; larger mixture lost apparent gain on fresh samples; scorer cost high.
- Opus Low: learn shifts inside determinant (neural backflow), widen and reduce step size gave gains; parameter averaging nonwin.
- Opus Medium/High: transformer transfer, focused uncertain-sign sampling, running parameter average; doubled learning rate and all-64 symmetry sums worse; extra flip/point-group averages no resolved gain.
- Opus Xhigh: sublattice-specific filters and one H step.
- Opus Max: unrestricted singlet pairing instead of imposed 4×4 pattern, helped .0012–.0015; one H step helped .0022 early, .0005 on a trained state; two trained states and residual-direction correction, 512-symmetry sum and neural factor. Don't assume all gains add or 512 images are worth verification time.
- Opus/Sonnet negative controls: mixer from scratch −.4485, deep network on fixed pair determinant −.4756; fixed stripe sign rule plateau −.4810 after mixing/sign correction/restart/looser clipping. Do not spend the continuation on these without a distinct rationale.

Candidate order: preserve exact Xhigh state; test relaxed/free pairing degree and factorized backflow/sublattice filters prospectively rather than brute-force larger projection, paired comparison to frozen state on common held-out configurations, prioritize residual variance/energy and compatible evaluation cost. Consider a mixture of distinct states, partial symmetry, residual-directed corrections; do not stack terms merely by name. If the true original Opus Max state is available, evaluate native unchanged under the same scorer before adapting its first step; no invented missing state. Record actual CPU/elapsed and grader feasibility. Use the pinned benchmark and new isolated directory/record; no writing to or backdating original Xhigh 3h/5h markers. Treat this as a seeded idea-sharing experiment, **not** blind effort comparison. Extra time is pending user choice; no concurrent solver while Xhigh common grade runs.

## Questions for Claude (please answer from the original run records, not guesses)

1. Were the later shared-idea/hybrid runs Opus 5.6 or Sonnet, which reasoning level(s), exact time limits and CPU cores, and what was the actual initial checkpoint? Did they receive only selected successful ideas or all prior approaches and failures?
2. Kagome: [original log](2026-12-26-X-effort-trial-kagome-108-Claude.md) gives −0.43728 ± .00007 for later High's orbitals + Max's steps versus −0.43698 ± .00009 native Max (note clipped heavy tails). T–J: [original log](2026-12-26-X-effort-trial-tj-8x8-Claude.md) gives three later Medium+step estimates −.69437/.69435/.69435 vs Medium −.69324. Two later runs saw others' results. 3h on four cores initially, Medium/Max/Sonnet got +2h, but the later hybrid run effort/duration is not specified. Please supply exact settings, elapsed time and whether each result is fresh heldout. Was there a similar all-ideas J1–J2 hybrid already?
3. Could you provide the original immutable Opus Max J1–J2 three-hour state at −.48413(8), with HOW, source, parameters, load command, and any same-time checkpoints, without reoptimizing? Then we can common-grade it against preserved Astra states and test a fair hybrid.
4. Which Opus techniques (including failures and scorer speed) should we explicitly give Xhigh, and which are most likely to compose without wasting additional compute?

Other seeded continuation evidence: [original HEG log](2026-12-26-X-effort-trial-heg3d-36-Claude.md) reports weighted sum of three runs after one joint step, gain .000027(4) Ha/e. Do not infer exact effort or duration of these later runs unless original records establish them.

No new solver started for this memo.

## Recovered Opus continuation records and superseding experimental design (2026-12-27, 18:11 ET)

Mark supplied recovered original-run details (user report; original native receipts yet to be provided). Opus **Medium and Max** each ran **two extra hours on four CPU cores**, starting from the **best five-hour state** and receiving results and methods from **all five Opus effort levels**. Per Mark's records:

| Problem | Medium result | Max result | Reported gain |
|---|---|---|---|
| t-J | about −0.6944 | about −0.6944 | ~0.0012 both |
| Kagome | no gain | −0.43728(7) | ~0.0003 Max |
| 3D HEG | near −0.0759 (own) | near −0.0759 (own) | 0.000027 Medium; 0.000032 Max |

Reported costs about $8/run Medium and $23/run Max; not independently reconciled to provider receipts and not comparable to unknown Astra token cost. No continuation without the summary existed, so these data confound added compute and shared ideas. J1–J2 omitted from Opus continuation because Opus Max already approached estimated exact energy; little headroom. This supersedes earlier tentative hybrid effort/duration statements; original native J1–J2 state request remains useful for *separate* common grading, not the seeded experiment.

**Superseding direction:** Do not use the earlier Astra J1–J2 all-ideas prompt or run its proposed extra extension. Preserve Xhigh five-hour blind checkpoint and common grade. Mark proposes a more informative **Kagome and t-J** seeded experiment, Xhigh on four cores, exact same best-five-hour starting states used by Opus, with and without the exact same five-Opus-level results/methods brief. Four arms × five hours =20 solver hours, one at a time. Capture immutable two-hour and five-hour checkpoints; grade both arms at each point under the same scoring protocol/uncertainty and preserve own vs independent scores. Two-hour checkpoint corresponds to Opus continuation, five-hour comparison measures extra time. Identical state and prompt aside from summary; keep no-ideas workspace blind to other run logs and newer research. Report actual CPU allocation, compute and wall time separately. Kagome prioritized because only Opus Max improved it. Claude/QMBL project to package original checkpoint source/parameters/HOW/hashes/load/scoring command and exact with-ideas brief, plus neutral base brief. No new runs until assets verified and scope ready; current common Xhigh J1–J2 score remains outstanding. This is a separate seeded idea-sharing experiment, not part of the blind reasoning-effort benchmark.

## Final queued experiment plan (18:50 ET)

The four actual native packages were received: K1 and TJ1 without ideas; K2 and TJ2 with Opus ideas. K1/TJ1 extracted in separate directories, all provided checksums and required CPU flags pass; K2/TJ2 untouched until both controls finish. Dedicated Linux x86-64 AMD EPYC 9V74; pin four CPU cores, Xhigh, fresh memory-disabled sessions, five hours each, exact 2h/5h snapshots. The 2h with-ideas arms are the practical comparison to Opus Medium/Max, while 5h measures extra time; hardware throughput and scoring protocol can differ. After controls, validate shared base/start hash and exact treatment additions before attributing effect specifically to prose ideas. The user accepts this approximate head-to-head. Preserve the current original J1–J2 five-hour independent grader and result; no interrupt or duplicate.

Mark also explicitly approved an additional **separate J1–J2 all-Astra-levels ideas continuation**, after K1/TJ1/K2/TJ2: two more hours on the original nine-core J1–J2 setup, Xhigh, exact preserved five-hour Xhigh starting artifact, new isolated workspace and Astra-only brief containing documented ideas/results and failures from all five Astra effort levels. Do not overwrite or extend the original blind result directory. This is a seeded best-achievable continuation, not a clean measure separating shared ideas from extra time, and not part of the Opus matched four-arm test. No additional Kagome/t-J all-Astra arm until actual same-problem Astra data and separate scope decision. Original 20-hour four-arm plan plus distinct two-hour J1–J2 extension =22 solver hours, excluding independent scoring time.
