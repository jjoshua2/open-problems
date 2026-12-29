---
item: X-Holstein-P30-g114891-finite-gap-projectors
agent: Dot / molecular_independent
model: unknown
effort: unknown
kind: check
core_hours: single hosted exact arithmetic, peer <1s; actual CPU/RSS unavailable, no new solve
gain: first finite global gap lower >=.002778984t and four projector bounds; no energy endpoint
date: 2026-12-29
index_commit: 37d5e8db07692a7086afd900a1a27f93246383df
system: Holstein/chain_30_P_f1_w0.5_g1.14891
method: transfer rigorous all-momentum vacuum modulus gap and four bare phonon projector bounds to fixed original-coordinate rank4 witness, inherited verified k0 pole -3.09
prior: research/certified-Holstein-six-finite-momentum-gaps-phonon-projectors/README.md and rank4 proof f478c52
baseline: exact U -3.151794180920, valid prior beta -3.09, strict L -3.151805861843, rank4 full variance7.21812971159908996e-7; no prior all-momentum gap/projectors for this exact coupling
control: passed prior exact frozen norm/H/H² and k0 pole, independent all16 local action values and exact first q chunk, Machin cosine directed bound and determinant next-shift control
comparison: trace error .013748799; vacuum [.105697,.133196], origin [.106297,.133795], adjacent either [.026441,.053939], four-state union [.265933,.293432]. Exact p floor .105697837, delta .061794180920, c .043704490; all-momentum gap>=.002778984t passes .0001. Unique finite ground. No lower/upper energy change.
retry: distinct other unresolved physical property or held-out problem only; no repeated rank/target sweep
outcome: helped
evidence: certificate
evaluator: exact local frozen wavefunction action and full inherited moments; trace distance, vacuum-loop nonlinear modulus and rank-two determinant; independent alternate forward scatter
artifacts: research/certified-Holstein-P30-g114891-finite-gap-projectors/independent/README.md and both manifests
branch: research-index
commit: same archive revision
pr: none
---

**Question.** Prospectively reserved 13d54ef79bc920e446afc7f0995ddc3f80af5fee. Previously excluded literal strong P30 g=1.14891252931 from six-case projector/gap transfer due old strong precision miss. No further wavefunction optimization. Use valid prior Q5 beta−3.09, not rejected Q6 strengthening.

**Evidence.** Exact original gen5 first59 BFS states, actual44 q/20 Hq/9 H²q/4 H³q used for four literal amplitudes; exact rank4 norm/mean/variance rederived from M0..8. Pure trace distance .013748799, one error per event/union. Four exact bare-projector ranges above. Nonlinear modulus of k-sector eigenstate compared with k0 leaves vacuum loop c; finite discrete nonzero minimum c=.043704490, p_vac lower .105697837, delta=.061794180920; rank-two determinant grid at s=.002778984 positive exact5545248286141199/2500000000000000000000000000, next tick negative. The latter tests sufficient scalar bound, not actual gap upper.

**Independent review.** Alternate forward scatter gen5→4→3→2 exact local16 H⁰..H³ values, rank4 norm/mean/variance and trial probabilities, strict binary square-root bracket all match. Full oscillator modulus and minmax proof, rank-two trace/determinant exact. Unique true finite global ground and finite first gap≥.002778984t, full nonzero momenta covered. No new energy endpoint, actual gap equality/upper, bulk phase, effective mass. Independent hosted <1s, no optimizer or VM.
