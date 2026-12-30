---
item: X-Hubbard-P36-half-U2-momentum-cone-Kelley
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T13:22Z
branch: research-index
index_commit: 417ede69a6e39138ceb29b1582af12e14f94f9a9
system: Hubbard/square_36_P_18_2
method: fixed identical momentum-diagonal cone family via explicit c0 elimination and deterministic bounded exact-separation Kelley LP, 56 profile variables plus gamma, no auxiliary epigraph variables
prior: original P36 structural full PASS and IPM fallback blocker; direct no-crossover IPM guard PASS but exact candidate normalization and 3347 rows FAIL, no demonstrated infeasibility
baseline: literal actual P36 U2, fixed18+18 t1 source1c47fa790fd124792a7ecf2c6bc18647e31ad052, prior L−41.86836, sole target−41.8. Same exact frozen six structural files and independent complete h/motif counts, source prior d0b9e68cdf4af892e99a5791f56c7fb7a59d0af0c8f15209e347f198f07a3088, direct nonwin a3809e59c46c8bf3ee4253d663c24d516da33e2d57eda3287bfbb59c5b12c777. New design manifest779184259b2a5004f0090f2fc01955da15b7b4e8b05e79c88eb8d0920e676b17. No numerical candidate evaluated in design; previous native postsolve misalignment diagnostic only.
change: same physical W_h(c)=(b_h·c−10Σ M|a·c|)/180 from literal exact integer coefficient h, fixed target L−209/5; all signed cuts B_hσ·c>=180γ, equality at sign of exact trial q. Eliminate fixed c_-28=1 explicitly, 56 c plus gamma, 2^-30≤c≤2^20 unchanged, initial57 diagonal-only lex first per E (necessary relaxation). Fixed scaling /180, exact canonical integer cuts, signed128 full separation at nearest ties-away dyadic q2^-40 with c0 inserted exactly. Sole deterministic constraint generation: up to32 fresh explicit bundled HiGHS dual-simplex solves, solver=simplex, strategy1, presolve off, IPM iteration cap0, crossover off, threads2 feasibility1e−8; guard exact option readback, zero IPM/crossover counts and no fallback, native Optimal length57 finite vector otherwise stop. Per iteration evaluate all54964 exact rows and positivity/bounds; stop first full true PASS; otherwise up to8 novel most-negative cuts per E, sign zero +1, order W numerator then h ID, exact dedupe all historical cuts, verify B·q equals exact W numerator, freeze every candidate/log/cut provenance; stop duplicate stall, cap, any fault or negative terminal. No new family or target, no rescaling/retune, alternate solver or extra iteration. This is one predeclared deterministic exact-separation experiment.
gate: exact C PD and all54964 true signed128 W≥0, fixed q0 and bounds plus complete independent exact replay give L−41.8t gain .06836. Evidence insufficient if any gate, solver/guard or cap fails. Independent proof need not rerun optimizer, check full terminal q and row enumeration/cut chronology. No family or physical infeasibility claim, no upper/FP32/phase/official verdict.
budget: 2CPU/30min/3GiB (prefer own 2.5GiB conservative), aggregate headroom guard512MiB; at most32 LPs and14193 rows/~810k nnz, no expensive physical matrix, no GPU/WSL/public changes. Stop at cap; last recommended bounded attempt for diagonal family; redesign separately or stop if nonwin.
---

Actual preclaim audit174a147cfc2506efcd37da484c1f981fc8535f8e6d0344574d152326a0562a32 clean. Literal source, independent structural proof and direct nonwin preserved. New mathematical formulation, same physical family and unchanged exact gate, no trial performed during design.

Scoped exact NONWIN duplicate stall iter18/32,842 negative; unchanged lower. No physical/family infeasibility. Independent audit FULL PASS on scoped nonwin. See research/hubbard-P36-half-U2-Kelley-nonwin/RESULT.md.
