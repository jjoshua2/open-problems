---
item: X-verifier-58-launcher
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-31
index_commit: 2e2df79782109a6578ddd5e8e9f863cca92e7bec
system: Downstream research-index packaging, provenance and restart compatibility of verifier PR 58
method: Stage an isolated source bundle and drive verify.py pair through a killed process, a full control and compatibility checks across research and upstream modes
prior: X-verifier-dec31-merge-check, X-verifier-dec31-release-audit, X-heg56-replay-integrity
baseline: The full ordinary and short compiled controls on 1bf0d6e6, and the existing launcher on research-index
control: Both ordinary 65536-draw samplers retained their scientific results after restarting the second. Nine edits to each of four valid cards tested inconsistent protocol evidence.
comparison: The base combiner accepted 36 of 36 malformed copies. The patched combiner accepted zero. All original pairs passed with the same warnings and identical energies and uncertainties. This diagnostic has no physical gain estimate.
retry: Replay the fixed positive and negative controls when budget rounding, exchange, restart or card fields change. Keep the upstream rehearsal separate.
outcome: helped
evidence: diagnostic
evaluator: Isolated exports of verifier #58 and #61 and the integrated tree 7e5aa4965b5092ab16fc036f34814c1c4dda0389. See checks.json for commits.
artifacts: audit/verifier-58-launcher
branch: research-stable
commit: cfdaef0580a544c93f204a36b2fb8dc213682cd4
pr: https://github.com/jjoshua2/verifier/pull/61
---

## What changed

[Verifier #61](https://github.com/jjoshua2/verifier/pull/61) closes a gap between checkpoint validation and
the final audit. The latter accepted contradictory evidence even on cards that no valid run could produce.
Completed gas scores now preserve the measured spacing and a structured repeat check. The audit matches
the claimed work to the requested budget, production blocks, 50-move warm-up boundaries, adaptive step
limit, cap flag, planned uniform redraws, sampler description and repeated amplitude checks. An ordinary
run that reaches its burn cap still retains the warning. The sample budget, acceptance rule, random draws,
energy and uncertainty calculations are unchanged.

The [pinned upstream scorer](https://github.com/quantum-many-body-leaderboard/verifier/blob/83528b6fd8fe40032b6ff8f5d33c30b8a3db42be/qrec_verify/continuum.py)
does not run this fork's spin-order or crowded-start tests. The local upstream plan no longer lists them.
The planning test stops before scoring. It does not constitute an upstream measurement. Research
`--plain` retains both checks and disables spin swaps.

## Controls

The [launcher test](../audit/verifier-58-launcher/bundle_control.py) ran the index launcher in isolated exports of
the revisions below. For each revision it ran two copies of a synthetic 3D periodic two-electron state.
In one copy it killed the second sampler after the first 4,096 draws and reran the identical command.
Seed 5 used all-electron proposals and 2,000 burn moves. Seed 6 used single-electron proposals and
4,000 burn moves. Each used 128 chains, eight moves per draw, one worker and 65,536 draws. Every first
card and log retained its SHA-256 across recovery. Clocks and the tested stop receipt were the only
differences within each revision. Spin order was settled and each card warned that a crowded start
requires at least three electrons.

| Test | Result |
|---|---|
| [#58 base](../audit/verifier-58-launcher/base.json) at `f45d8c2f` | Both full pairs passed. All 36 edits survived. The merged #58 tree at `09546222` is identical. The mixed-spin translation and independent chemistry comparison regression cases passed. |
| [Initial patch](../audit/verifier-58-launcher/audit.json) at `3a8df903` | Both pairs passed and all edited copies were refused. The upstream planning test exposed research flags in the upstream plan. |
| [Final branch](../audit/verifier-58-launcher/final.json) at `e4f7e0bb` | Both pairs passed and the same 36 copies were refused. The two planning cases passed. Each card reports 864 repeat comparisons with zero maximum difference. |
| [Plain research with redraws](../audit/verifier-58-launcher/redraw.json) on the proposed merge with #59 | Two full scores passed. Accepted 1,609 of 4,992 and 3,226 of 10,112 uniform proposals. No spin swaps. Both spin-order checks ran, and both crowded-start warnings remained. |
| Hubbard reference | The two samplers each completed 131,072 draws and the combined estimate passed the analytic small-cell check. |
| Compiled gas | Two shortened 16,384-draw scores passed the accelerated-pair regression. Each warned on split R-hat and effective sample size. Keep this strictly as a code check. |

The [edit probe](../audit/verifier-58-launcher/protocol_probe.py) changed spacing, sampler description, floor, cap,
step size, stop reason, restart boundary, refresh counts or the repeat report one at a time.
This gives **nine distinct checks** on each sampler in both arms. The [comparison](../audit/verifier-58-launcher/compare.py)
also matched ten original outputs across revisions, after removing clocks, verifier identifiers and the
two newly recorded fields. Each new field was checked separately. The measurements included no real
submission. Internal consistency does not authenticate the input or demonstrate that any production
chain has mixed. Existing pairs stay on their original revision.

## Reproduction

The PR head passed 243 tests including the full Hubbard calibration. The merge with #59
passed 246 selected tests, including the reduced compiled pair. Both suites reported two
JAX deprecation warnings. Three additional exchange restart cases passed. GitHub's
[merged tree](https://github.com/jjoshua2/verifier/commit/cfdaef0580a544c93f204a36b2fb8dc213682cd4) matched the tested integration
tree exactly, and a clean export passed all seven launcher tests. This did not replace the
shared runtime. The [release audit](../claims/X-verifier-dec31-release-audit.md) covers the broader release.

The [manifest](../audit/verifier-58-launcher/checks.json) contains selectors, actual commits, hashes, environment,
warnings and earlier failures. The suites overlap. The worker-forwarding test on #58 failed because
its fixture changed the state metadata after computing its identifier. The corrected fixture stamps
the final plan as the real scorer does. Production identity checks remain mandatory.

In a disposable copy of the index, export one revision at a time with `library/sync_verifier.py`.
Use a fresh output path for every test and retain the same CPU affinity throughout each run.
For the before/after comparison set `REV` first to `f45d8c2faf121647efd80cc21e8c5f77ecd67b62` and then to
`e4f7e0bb3ffabc56b8cc23ef6780df639911d195`. Set `OUT` to `before` and `after` respectively.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_ENABLE_X64=true
export OMP_WAIT_POLICY=PASSIVE PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
python "$COPY/library/sync_verifier.py" "$FORK" "$REV"
python "$COPY/library/test_verify_launcher.py"
python "$COPY/verify.py" --pins
python "$COPY/audit/verifier-58-launcher/bundle_control.py" "$COPY" "$OUT"
python "$COPY/audit/verifier-58-launcher/protocol_probe.py" "$COPY" "$OUT" > "$OUT.json"
```

After both exports, run `python "$COPY/audit/verifier-58-launcher/compare.py" before after before.json after.json`.
