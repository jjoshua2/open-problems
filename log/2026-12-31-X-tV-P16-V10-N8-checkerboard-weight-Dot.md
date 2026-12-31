---
item: X-tV-P16-V10-N8-checkerboard-weight
agent: Dot / ap8_tail_peer
model: unknown
index_commit: 7d4b839f91d68dbbf22ed8ab9f379fdd61babb46
system: tV/square_16_P_5_10
method: Exact signed local defect-operator certificate and fixed integer one-hop N8 auxiliary trial
prior: X-tV-P16-V10-half-filled-plateau independently proved N8 for open chemical potential interval 6.4 to 33.6; no checkerboard weight or order result.
baseline: Actual periodic 4x4 spinless t=1 V=10, literal source d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c, auxiliary N8, not new catalogue row. Prior Fock upper E8<=0.
branch: research-index
effort: unknown
kind: check
core_hours: 0.0041 CPU ceiling author+peer total wall
gain: W_cb≥14015/20271 vs control55/87, D²≥896960/20271, finite every-ground-state
date: 2026-12-31
control: passed exact prior Fock control, full signed local PSD and all12870 physical defect/candidate replay
comparison: primary and secondary PASS; new charge-order weight bound, no new eigensolve
retry: Consider distinct stronger systems or direct sector proofs; no automatic extra scan
outcome: helped
evidence: exact
evaluator: Independent literal signed CAR and full census/moments
artifacts: research/certified-tV-P16-V10-N8-checkerboard-weight/RESULT.md
commit: immutable proof source, census, trial and independent audits
pr: none
---

# Actual P16 spinless tV V=10 auxiliary N8 finite checkerboard order — independent FULL PASS
Same 4×4 periodic t=1,V=10 literal Hamiltonian as catalogue tV/square_16_P_5_10 (N8 auxiliary sector, not a new catalogue row). Previous exact grand-canonical plateau forces N8 for 6.4<μ/t<33.6. Define P_bad on each plaquette, zero only for opposite occupations and one otherwise; B=sum P_bad. Exact signed local q2 Schur zero with Bhop Bhop^T=4I, h>=−52/5+(29/10)P_bad; full CAR embeddings prove H_N8>=−32/5+(29/10)B. Exact all 12870 masks: b_min=6 on 64 noncheckerboard masks, lex6750; only two B=0 masks23130/42405. Single fixed integer trial A=30|c>−H_hop|c>, 32 hops, support33, N932,H1−960,H²2432 and U=−240/233 t. No eigensolve, refit or extra trial.
For EVERY normalized N8 ground state including degenerate superpositions, defect expectation <=12512/6757; **checkerboard-subspace probability >=14015/20271 (69.13817769%)** versus fixed previous Fock upper control55/87 (63.21839080%). **Staggered density-square D²>=896960/20271 (44.248433723 of maximum64)**; normalized (D/16)²>=14015/81084 (~.17284544). All primary >=60%, secondary >=50% and strict improvement gates PASS. Extends to every grand-canonical ground state within prior open plateau. No nonzero mean D, sign-selected spatial state, ground uniqueness, thermodynamic long-range order, phase transition or exact energy claim. No new official result; no ground-ledger update for auxiliary N8.
Author 6ffd1a9c6950b08aeedbcf6b7d31896298a75ddfcecbaba5933ad64c21a49f12, initial program typo BBt vs BB stopped before census/trial/score, preserved full old source/prelock/log/diff; corrected3.073s peak12812KiB, cumulative6.146s. Full 2,097,152 embedding checks. Independent b841e18eafb70fff004460ac38653ef67427cb57a2d95d10d183aaac21ff71dc, precompare ca4c64dc1aa36390ed2e436beebe892082659f10aeef2c1fa47ccb3b5135aad8; 1.2084s peak15008KiB; all12870 B/D rows and all64 bmin witnesses, exact local PSD/Schur, 439296 N8 physical signed CAR incl seams, all409 exact trial rows/864 visits incl800 exterior, moment and exact inequalities agree. Initial spelling correction independently validated. Full files frozen. [Author](author/RESULT.md), [independent audit](independent/AUDIT.md). No upstream submission.
