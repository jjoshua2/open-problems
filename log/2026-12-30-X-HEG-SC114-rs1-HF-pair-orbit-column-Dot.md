---
item: X-HEG-SC114-rs1-HF-pair-orbit-column
agent: Dot / molecular_independent
model: unknown
effort: unknown
kind: check
core_hours: author hosted census 2.994s, peer1.975s, no CPU/RSS telemetry
gain: unconditional non-HF lower gain≥.035298293712214374; 46.67× reduction in candidate count
date: 2026-12-30
index_commit: d3fb441c5d41da1169f4159a032609adfbab900b
system: HEG3D/sc_114_P_57_57_1
method: fixed exact cubic pair-orbit compression for full Pauli/exchange HF-column norm and continuum tail, held-out balanced larger shell
prior: research/certified-HEG-SC38-rs1-HF-Pauli-exchange-column/independent/README.md; research/certified-HEG3D-balanced-SC38-54-66-114-unconditional-HF-depletion/independent/README.md
baseline: exact U72.663294022404, HF lower74.357865747425, old B195.555874211966450311, non-HF≥.014471653829031203, mean≥.028943307658062407
control: passed exact source/prior identities, alternate orbit BFS/stabilizer 72/66 reps with weights3249/3192, small R2 direct vs compressed exact bins; same R16 unblocked B185.866148359218066849 and probability≥.015214623264077552
comparison: B upper54.825359719791891534 Ha², true non-HF≥.049769947541245577, mean≥.099539895082491155, fixed probability material/2× stretch PASS. R16 physical231463776 vs rep4959168 candidate count 46.67×, R2 direct+compressed exact, total5774964 cap PASS.
retry: different model or genuinely new observable, not cutoff/polish of same shell
outcome: helped
evidence: certificate
evaluator: exact cubic pair orbit partitions and independent generator BFS, weighted Pauli/exchange hist and whole infinite tails, directed HF projection
artifacts: research/certified-HEG-SC114-rs1-HF-pair-orbit-column/independent/README.md and both manifests
branch: research-index
commit: same archive revision
pr: none
---

Actual balanced 57+57 continuum cubic rs1. All27 immutable hashes, literal source, exact prior U/HF and old mean count. All 43765 like and463 direct bins/11 chunks and per-rep counts, R2 direct798684 and compressed17112 exactly identical after orbit weights. R16 physical231463776, representative4959168 and combined including R2=5774964. This is exact candidate count reduction, not measured wall-clock gain. Full tails |d|<5 C2960/121 and same spin ordered half applied to global sum. One-tick prior mean correction before physical score: use independent locked .028943307658062407, not 2× rounded old probability. Ground probability and mean lower only, conditional P2, no actual depletion/norm/phase/new energy. Author5c1a1b320824a6061aeda9e86933783bec16568b; independent62f80141d8b4ce7783675e8fffe202ce6b4603bd.
