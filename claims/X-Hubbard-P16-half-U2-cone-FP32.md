---
item: X-Hubbard-P16-half-U2-cone-FP32
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T12:16Z
branch: research-index
index_commit: 8665db0b3cfd4ea4ba6916715203b6313017fabc
system: Hubbard/square_16_P_8_2
method: fixed literal periodic P16 spin-reflection cone resolvent and independently rebuilt real matrix-unit basis; full exact residual and all-block positivity
prior: four signed PA16 half U2/U4/U6/U8 independent FP32 cone successes; X-Hubbard-P16-half-U2-fixed-ground-trial exact evidence PASS but energy gate NONWIN
baseline: actual P4x4 fixed8+8 U2 sourceec2a26f5ccf41df4d363f149e26c3c6eb4691301, U−18.017571724200t misses −18.018 gate .0004282758, V≤1.8437842e−17 residual≤4.294e−9, q SHA7c61b3b8f560e7842b3e002f6730048eda003decb1326b252285eeeb703666bb; L−18.0796t, PH+16. Existing AFQMC/VMC but no ED source row.
change: preflight actual periodic signed wedge representation 64 D4xD4 actions with site phases +1 and all P seam hops−1; full 2,593,116 signed compatible reps, 88,517,824 raw visits and complete D² physical coordinates independently checked. Rebuild all25 P real irrep multiplicities by exact character sum and selected W=64P_11 columns via orbitwise integer idempotence W²=64W, symmetry, exact modular rank over65521 equaling exact character multiplicity, full Σd m=D12870 and Σm²=2,593,116, actual support count and checked factor arithmetic. No borrowed PA block ranks/bases/support. Stop preflight failure. Fixed sole ell=−34.017571824200 attr (U−16−1e-7); reuse sole P frozen ab686f8010a48964658e9cbcb96d557c24f2dc6a71128f0404bdb13db12f70818d, same80-digit fixed positive LDL solve (T160−ell)c=√12870 e1, float64 coefficients, one159 replay, C2^-24 ties away and exact full residual ||(A−ell)C−I||²<1. Same fixed 2^-10 margin and 2^-40 factor rounding, exact all-block PSD using rebuilt P W, new integer bounds if needed only before calculation. No target/solver/candidate scan, stop first failed gate.
gate: full nonzero C PSD and R=(A−ell)C≻0, exact positive ground trace theorem for actual connected bipartite periodic U2, physical L−18.017571824200, width1e−7t if independent proof. Distinct FP32 accuracy goal, not U ground trial gate rescue. No lower from small residual or approximate Cholesky, preserve failure.
budget: 2CPU/30min/3GiB, exact resource and overflow preflight, no full dense C/R, no WSL/GPU, independent peer mandatory. No public edits from worker.
---

Actual auditca517ed92500d28f1172781634b3e0d12439758560379fee68809da55b6f2aea clean. P ground peer manifest6ca6dfb7070e4806e811415567ac0fb89651d1a614e8824554d9a22dc5e0ac1d and frozen q/ab checked. Archive exact trial and fixed nonwin with claim. First literal P geometry cone, no retrospective gate rescue.

**Done:** independent periodic-specific all25 exact W and block PSD, full C/R PASS; E0 [−18.017571824200,−18.017571724200]t width1e−7 unique FP32, original energy threshold NONWIN and impossible by L.
