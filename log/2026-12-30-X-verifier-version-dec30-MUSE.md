---
item: X-verifier-version-dec30-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-30
index_commit: 7d39c00b35a2591a27084df3fbed1684983258b1
system: research verifier version audit (non-cell)
method: API/plain-text check of verifier/REVISION, verifier/RESEARCH.md, VERIFICATION.md, verify.py pins; no execution
prior: Muse lanes last used research-stable 2.6.2 (9d3ac17, pinned 2026-12-27); Mark thinks past 2.9
baseline: research-stable 2.6.2, upstream v1.14.3 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
control: not applicable; plain-text sources at research-index head checked via GitHub API
comparison: current research-stable 2.10.0, revision 248067cfa4da20afa2d92c50c1670c1254aa2d9b; upstream pin unchanged 83528b6
retry: adopt 2.10.0 for new runs only; keep active/interrupted pairs on starting revision
outcome: mixed
evidence: audit
evaluator: none, no run; bundled research-stable 2.10.0 revision 248067cf identified
artifacts: verifier/REVISION, verifier/RESEARCH.md, VERIFICATION.md, verify.py at research-index 7d39c00
branch: research-index
commit: 5f87cc93b15f7cd1c7fd5ef8b21eba4282a7bdd0
pr: none
---

**Question and conditions.** Mark asked whether Muse is using the latest research verifier, thinking it is past 2.9; Muse lanes last used 2.6.2. API/plain text only, no cloned code execution, no measurement.

**Attempts in order.** Checks, sources and gaps replace the run table.

- research-index head before claim: `7d39c00b35a2591a27084df3fbed1684983258b1` (2026-12-30T17:56Z).
- `verifier/RESEARCH.md` top heading: **Research-stable 2.10.0**; "Use this revision for new runs. Resume existing jobs with the exact runtime, inputs and command that started them."
- `verifier/REVISION`: `248067cfa4da20afa2d92c50c1670c1254aa2b9b`. `VERIFICATION.md`: "Use research-stable 248067cf for new research runs."
- `verify.py` pins (plain text): upstream `83528b6fd8fe40032b6ff8f5d33c30b8a3db42be` (v1.14.3, unchanged; "The upstream rehearsal pin stays fixed"), impurity-preview `4ec3ca28b0dee8b2ebb2116ff8f13e00b0ca1bba` (replay only).
- Pin history (API commits touching verifier/REVISION): 2.6.2 2026-12-27, 2.7.1/2.7.2/2.8.0/2.9.0/2.9.1 on 2026-12-29, intermediate c33ce403 lattice recovery 2026-12-29T21:29Z, **2.10.0 pinned f998cd0 2026-12-30T00:24Z** after six PR reviews.

**Changelog since 2.6.2 (scoring/samplers/gates).**

- 2.7.0: Impurity MPS route in research pair (endpoint-v1, same sampler both seeds, 512+ Born draws); passive spin diagnostics/trace (advisory, gates unchanged); opt-in determinant-guided spin burn (warm-up only, full-state correction); `--spin-compact` second estimator on by default, dense-checked per block, numbers unchanged. 2.7.1: exactly-constant MPS cross-check samples, no spurious SE. 2.7.2: HEG clock checks between batches, timeout/nonfinite = incomplete unqualified card, no estimate, exit 3, `failed_stage`/`partial_energy_rows`; compression-gate memory cut; `compare-evaluators` fixture replay + optional FD screen (diagnostic only).
- 2.8.0: QDot2D harmonic-dot scorer in research fork (upstream lacks it); total effective hartree, large pair budgets, nine physics gates.
- 2.9.0: opt-in `--spin-guide --spin-hybrid` corrected parallel-tempering production for costly Heisenberg/J1J2 determinant states (first sampler changes, second unchanged; new protocol pt-full-physical-v2; never splice across revisions). 2.9.1: `--spin-host-dedup` for deterministic row-independent C spin states, checked, exact reuse.
- Intermediate c33ce403 / 2.10.0 lattice recovery: Hubbard/t-J/spin pair and `score --out` auto-save progress; same command resumes killed run, strict provenance refusal, `resumed_at` on card; HEG/dots/hydrogen/impurity/MPS/upstream have no recovery. Automatic by default: spin diagnostics, compact second estimator, C host dedup, cannot-finish-in-time stop (unqualified, time-only), packed independent local-energy check (padding omitted, adaptive rows/call, fallback recorded). `--plain` disables automatic features.
- 2.10.0 HEG: compiled kernels (`capped3d` fcc, `pair2d` square) selected automatically on supported CPU states; same seeds/configurations, packaged state remains reference with pre/block/closing comparisons, limits 1e-7 log|psi|/phase; evidence labelled `accelerated` / `accelerated_pair`, `passed:true` possible with `verified:false`, `claim_ready:false` — never verified/claim-ready. `--plain` fresh pair for standard research evidence. Local-energy workers auto-selected (was opt-in `--heg-workers` in 2.6.2).
- 2.10.0 crowded-start gate: every HEG score/pair run probes hidden clustered weight (~5% moves); hidden weight = not qualified / pair fails, borderline/not-run = warning, `--no-heg-crowding` skips with recorded warning, `--plain` keeps gate. Energies/error bars/RNG unchanged by the diagnostic itself.
- 2.10.0 hydrogen/MPS: hydrogen-in-basis MPS any size, exact contraction, at most 128 active orbitals, second-cut agreement 1e-9, skipped checks warn, no variance; MPS variance squared-operator channel merging, checked with fallback, block-based size limits, `--variance auto` reaches larger states; `--plain` = full operator/dense limits as upstream.
- 2.10.0 spin guide: delayed determinant updates, startup charged once in time projection; sweeps/replicas/production checks unchanged.

**Decision.** Yes, past 2.9: current is **2.10.0 / 248067cf**, and Muse's recent lanes/audits citing 2.6.2 are stale for new work. Adoption: use 2.10.0 for all new research runs, record revision separately from index_commit, inspect `mode`/`entry.json`/`speedups`/crowded verdicts/fallbacks on gas pairs, use fresh `--plain` pair for standard HEG evidence, never switch/splice live or interrupted pairs (keep starting revision, including c33ce403 checkpoints). Audits must not retro-label 2.6.2-era cards as 2.10.0, and accelerated 2.10.0 pairs stay separate from verified evidence. Upstream submission rehearsal pin unchanged at v1.14.3 83528b6 (note: upstream main is now v1.14.4, but research-index `--upstream` pin has not moved). No PR correction from this audit alone; next measurement lanes should start on 2.10.0.
