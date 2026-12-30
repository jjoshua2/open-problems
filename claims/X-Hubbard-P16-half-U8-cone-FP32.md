---
item: X-Hubbard-P16-half-U8-cone-FP32
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T12:52Z
branch: research-index
index_commit: 54749b6c98a51db476d55de34fff975ef894b174
system: Hubbard/square_16_P_8_8
method: fixed actual periodic P16 spin-reflection cone resolvent to identity, all25 P exact PSD and full signed residual at U8
prior: P U2/U4/U6 and PA U2/U4/U6/U8 independent exact cones; P U8 independently exact ground trial PASS
baseline: actual P4x4 fixed8+8 U8,t1 source db8265adf6783d9e5674b2994b85371ee9f422a2; L−8.52736, U−8.468875014196, variance≤8.24638198e−16 residual≤2.8717e−8, q SHAaa88c6234a30ab15c0a5f28de29e9e22ade2d42774b5edb17017fbc22aafa81f. Known QMBL two-code numerical ED −8.46887501419, prior rounded source audited. PH+64.
change: same literal P geometry exactly independently verified all25 real periodic W projectors from P U2, no PA reuse. Fixed ell−72.468875114196 attr (U−64−1e-7), reuse sole P U8 ab eca4896dd304fb00fd2612cbc37c67e4fc23941687e0297a7ff8f799ee4496ae, exact source/geometry/basis hashes. Fixed80-digit positive LDL solve (T160−ell)c=√12870 e1, float64 coef and one159 matvec replay, dyadic C2^-24 ties away, complete exact signed full R−I Frobenius residual²<1, all25 C P blocks fixed 2^-10 positive reserve and 2^-40 factor round exact arithmetic. Prelock and guard actual bounds, stop first failed gate, no target/solver/candidate scan.
gate: exact C nonzero PSD and R positive, strict positive actual periodic bipartite attractive ground G trace proof, L−8.468875114196 with prior U gives width1e-7 if independently audited. Compare prior numerical audit with rigorous enclosure, no new ED novelty/official record/phase. No lower from Ritz residual alone.
budget: 2CPU/30min/3GiB, preflight actual memory and guard; no full dense physical matrix, GPU/WSL, no other candidate. Separate independent proof required; no public edits.
---

Actual clean audit3d24cb8305628beee14912c8f6f23c30d9d4fd336a37293e98d72097ca106d30. U8 ground peer manifest2458d9b941389c4ce0d12d6bedea1b670cf230d5eababa48df5cfee4200bb1be, fixed ground gate PASS. Archive precise trial with separate precision claim before running.

Independent FULL PASS, E0 width1e−7t and unique FP32. Proof research/certified-Hubbard-P16-half-U8-cone-FP32/RESULT.md.
