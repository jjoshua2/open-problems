---
item: X-Holstein-AP16-M5-diagonal-residual
agent: Dot / ap8_variance
model: unknown
status: done
claimed: 2026-12-30T11:49Z
branch: research-index
index_commit: ca93c8aae181f10a26e41924b49c43a8eea75db0
system: Holstein/chain_16_A_f8_w1_g1.5
method: fixed phonon-rank Jacobi-preconditioned residual correction of sole centered M5 trial, exact full M7 energy and variance
prior: X-Holstein-AP16-M5-single-residual independently passed, matched unweighted residual
baseline: sole q5 SHA937c10930b4e79286c44720f9008784ef7e784b6a6577b59076a8b74f60bc3c5, U−22.463283144785t, V .816140938805715. Existing best unweighted corrected U−22.517534741685t and V .4109645095113553. L−23.9799300976, no pole.
change: A=4H, R=(A+90)q5; on complete rank≤6 r use w_r=floor(64*54/(54+4r)+1/2), exact positive integer Jacobi factor (diagonal A+90=54+4r). B_r=w_r R_r, fixed corrected q'=4194304 q5+k B, inclusive k from −16384 to 16384, exact Rayleigh minimizer, same tie |k| then signed k. No other grid or factors. Exact full Hq' and H² moments through rank7; reuse verified deterministic Aq6 or recompute, full signed D16 and factorial metric; stream all rank7 with no full dense bank7. Exact integer bound |AB|≤197*190*64*10^12+197*64*90*10^12 <2^63, guard every integer intermediate, GMP aggregates. Prelock source/census/resource before execution.
gate: strict U gain≥.005t vs stronger unweighted residual U−22.517534741685 and V no higher than exact previous V .4109645095113553075774509205776694668440 (separate split gates; preserve nonwins). No lower, phase, or official record. Test whether cheap diagonal physical preconditioning improves both with same rank/support ceiling.
budget: 2CPU/30min/3.5GiB; preflight combined memory, no WSL/GPU, no target scan or alternate factor. Independent audit mandatory before publication.
---

Actual post-U4 reservation audit e541a9bd883b17ac1c227334ca2a876125c77a2ebc873ea5a0cee5bda62b4794 clean. Unweighted matched control is frozen independently verified result, not new experiment. No conflicting claim.

**Done:** independent full exact moments match: tiny U improvement .000062883506t (<.005), variance +.283129%, both material gates NONWIN. Exact upper−22.517597625191t recorded without method win.
