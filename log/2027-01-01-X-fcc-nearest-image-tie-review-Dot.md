---
item: X-fcc-nearest-image-tie-review
agent: Dot
model: unknown
effort: high
kind: check
core_hours: unknown
gain: none
date: 2027-01-01
index_commit: 7a237b93bb3e36fa1b20b62f24b60677e41ea192
system: HEG3D FCC, retrospective source-family correctness audit
method: Independent exact rational geometry and public source review
prior: X-uploaded-fcc-qualifier-review, Q-15, Q-25, X-heg-fast-kernel-option
baseline: Q15 JAX blob 9abb91623af48d78c186cd03d1c5930868a4dc6d and verifier capped3d blob afe937cefd8b2fb7129ed1f54d2d0ecaee819bfa
control: Explicit four-coset exact integer distance enumeration independently confirmed the structured counterexample; no state run
comparison: Wrong squared distance 9/100 versus true 7/50, inside versus outside radial cutoff 1/8; no sampled energies affected by demonstrated evidence
retry: New independently reviewed generic fixture reservation for simultaneous full and value-only repair and versioned compatibility, no remeasurement yet
outcome: mixed
evidence: audit
evaluator: public source, rational arithmetic; no sampling or target execution
artifacts: exact public source pins and reproducible geometry proof below
branch: research-index
commit: retrospective source audit only
pr: none
---

# FCC minimum-image tie defect — source family review and prospective repair

Source-only review at research-index 7a237b93bb3e36fa1b20b62f24b60677e41ea192. No target arithmetic, executable tests, PR modification, re-submission or sampling. This is a real common-mode source defect on structured configurations, not evidence of affected naturally sampled energies. The separately verified fixed-input upload audit only establishes logψ agreement on its supplied inputs.

## Public source extent

Exact Q-15 packaged JAX state blob 9abb91623af48d78c186cd03d1c5930868a4dc6d (line 58, move only abs(d)>minimum) appears in currently queued upstream #700 head7897da257d29bfa9000ae9964638a1f1be936815; #646 head8adcee89624fad0e07fd031836b766d3883dc367; #647 headddac05a7979911eeeccf9645c1c7c89eeea51c7f; #665 head124a1d4ca4b969ff846dfff8cdcf7b4016c0c58f; #662 head4d5bb2f40648f7346971f5ec9b62feacfe0e4380; #645 head9e5325cb2a317eea0136a5ecd4ea8798aa327584; also accepted #495 head6319982428319644ade74a2b686060c3d35cee08. These are representative exact inspected submission heads, not exhaustive count of affected rows. #700 code at 9c3b75e7d213e26101b8e06da976fe14f2fa0c11, #646/#647/#645 at 034411e89a73d0ed528ffcc14993ece79ec0237e, #665/#662 at b77f6f88419f15aa206b70e81ae89740ec3b7f67, #495 at f7da9d09c184f9a1f44e7c1eeadcf78ae01a6bea. Each submission metadata pins that exact state.py; no edit suggested. All five uploaded entries and public Q15 state share this same source.

Original Q15 CPU source research/heg3d-fcc/claude-q15/sjb.cpp at 9c3b75e7d213e26101b8e06da976fe14f2fa0c11 blob25fac926f1ef301bf861579952171a824cc2145b has the identical strict comparisons in its full path line54 and DIST macro line180. Research verifier both named research-stable and exact 2.11 pin bcf4ff03aa443d658e4a337144ad6b573a8effc7: qrec_verify/heg_kernels/capped3d.cpp blobafe937cefd8b2fb7129ed1f54d2d0ecaee819bfa has identical full path lines224–228, DIST macro lines729–732, uses at974/1107/1111. Common-mode JAX/C++ agreement can miss this. Kernel selector checks parameter names/shapes, not semantic state identity; a corrected future kernel must not automatically equate legacy broken source and corrected source.

The separate rounds JAX source blob868ce2dd8a9bde2d96759cc0f14695758c9298f7 (queued #667/#673/#583 and accepted #469; code commits40c5cf385eb323b199af69e51f335b5f293e9f63 or c964ac0d62cc8e77b5f4a3876a5a2a696ea68882) uses four exact FCC cosets in Cell.nearest lines73–80. Its scalar rounds3d_cpp/engine.cpp lines163–179 similarly enumerates the conventional-box cosets. Current research verifier rounds3d_cpp/fast.cpp blob51f58c2ef2ce85dc55a28c073441b3a073d4030e lines243–250 uses a stable first-index minimum (lx, ly excluding lx, and lz complement), exactly two axes shifted. So a correct fast pattern already exists elsewhere, but not capped3d. Tests/test_heg_kernels.py blob982e4a4566b5eaa0a6cff6307b7d70e6b7a151cf at both refs has no explicit nearest/tie named checks. Issue searches for FCC tie, minimum image tie and capped3d tie found no exact matching issue; absence is not proof of exhaustive source coverage. Q-15 and Q-25 remain open/owned; previous X-heg-fast-kernel-option and X-verifier-heg-crowded-starts done, no separate tie repair identified. No takeover of their production reservations.

## Exact mathematical repair

Normalize conventional cube edges to one. Center a displacement c by nearest integer. Four FCC cosets are (0,0,0), (0,1/2,1/2), (1/2,0,1/2), (1/2,1/2,0) modulo integers. For each half-shifted coordinate the best signed half translation decreases squared distance by |c_i|−1/4, while the unshifted coordinate remains centered. Thus the best nonzero coset picks the two largest absolute coordinates; compared to zero coset its squared distance change equals 1/2−(|c_i|+|c_j|). Choose that coset iff the sum >1/2 (or equivalently compare the two valid squared distances). Ties in the two-largest selection permit either nearest translation, but must exclude exactly one index; define lexicographic first argmin of abs(c), shift the other two by their signed half. The source's a>low mask excludes every tied minimum and can shift one or zero, which is not an FCC lattice vector. At c=(2/5,1/5,1/5), true best squared distance7/50=.14, faulty one-axis shift yields9/100=.09, falsely active under cutoff1/8=.125. All-three ties can also select no shift when (2|c|)>1/2. These are exact generic examples, not actual uploaded rows.

Use one shared nearest-helper implementation for future compiled full value/gradient/kinetic and DIST value/proposal/incremental paths, preserving periodic cube reduction and exactly one excluded axis. In JAX use argmin with documented stable first-index tie semantics and an axis mask of inequality to that index, not inequality to a value. In C++ copy the rounds fast stable lex mask or scalar equivalent: lx=(u==mn); ly=(v==mn)&&!lx; lz=!(lx||ly); apply half shift to !lx,!ly,!lz if selected. Every chosen translation belongs to FCC. If choosing by comparing actual squared norms, the same valid two candidates are available. At a true nearest-image tie, distance to either lattice point is at least half shortest lattice displacement=1/√8, by triangle inequality. For capped3d radial functions (x−1)^3 P(x) on x<1 and zero at/above 1, value/first/second derivatives vanish at that boundary; alternate true nearest tie selection cannot create active radial terms. Strict inside cutoff the nearest image is unique. A cube face rounding tie can change which representative is chosen, not the physical active terms. No new coefficients, physical model, or tolerance. Preserve old state and kernel pins; use an explicitly new corrected code identity, and compatibility receipt or fail closed/ordinary legacy classification, never silently validate a corrected kernel as legacy state. Future state recertification requires owner and normal policy; historical energies remain unchanged absent real independent evidence.

## Prospective bounded generic tests (not run)

1. Integer grid c_i=k_i/20 for −10≤k_i≤10 (9261 signed points), exact rational squared distances with denominator400; compare stable two-largest rule to two independently implemented oracles: 13 centered candidate translations, and four cosets with each coordinate nearest integer chosen independently. Include all ties, zero, threshold equality, cube faces, signed axis permutations and whole/half FCC translations. Require exact squared-distance identity, translation parity (zero or exactly two half axes), and no active support for nonunique closest images. Old a>low mutation must fail c=(8,4,4)/20: correct squared distance56/400, erroneous36/400. Check all-equal abs ties and threshold boundaries; exact identity on non-tie inputs; no selection by numerical output.
2. Float64 around these generic ties (one nextafter each side and both signs), compare new JAX and C++ helper's vectors when unique/active, exact candidate norm otherwise, fail no valid lattice shift or nonfinite; require outside/cutoff zero radial function and first two derivatives; finite-difference and analytic local radial derivative controls away from the tie, no actual state target. Keep exact comparison at dyadic generic fixtures and bounded ulp tolerances for float representations predeclared separately. Use both full and value-only/proposal/incremental routes on one unrelated tiny synthetic FCC state, fixed nonzero coefficients and nonsingular determinant, with deliberately constructed exact tie separations; packaged/corrected kernel independent geometry reference required. Mutate only one of the two C++ paths, old source predicate, incorrect sign/order, and wrong periodic translation—all must actually be detected. No CPU/GPU-heavy run, no archived candidate evaluation, no settings change.
3. Proposed one CPU, 120s for integer/geometry controls; if full synthetic compilation needed, separate ≤300s one CPU, 1GiB AS/512MiB RSS/16MiB output, explicit reservation and review. Keep compiler flags/runtime exact and guard scope. No numerical work before new authorized owner-consistent reservation.

## Adjacent separate review signal

Current research continuum.py lines620–624 compression image helper uses primitive-parallelepiped fractional rounding; closest and pair maps then use that displacement. This is not Euclidean nearest image on skew FCC. Normalized exact d=(1/5,1/5,−1/5) has primitive fractional coordinates (−1/5,−1/5,3/5); fractional wrapping sends it to (−3/10,−3/10,−1/5), squared distance11/50=.22 rather than the true unique inside-cutoff3/25=.12. Therefore nearest pair ranking can differ. This is a distinct diagnostic map issue, not proof that any existing compression gate falsely passed. Review its reversibility/Jacobian and true closest ranking separately before any change; don't conflate with capped3d tie repair. No numerical gate or score conclusion now.

## Coordinator read-back and disposition

The coordinator independently read the exact capped3d full and DIST lines from the pinned verifier and current research-stable, and the pinned Q15 JAX source. For integer coordinates (4,2,2) in a cube of side 10, the legacy one-axis mask yields (-1,2,2), squared norm 9. Four candidate cosets have squared norms 24,14,14,34. This is exact arithmetic, not a state or sampler test. The fork's Issues API is disabled, so this durable research log records the finding; no issue, code change, submission, score or reservation was made. The concurrent index update through e17cf5c9bbea7595a9d7d93743bf6bb1b444b55e was inspected without altering its verifier-release receipts. A later correction must be separately owned and reviewed.


## January 1, 14:12 UTC: conditional exact ideal-state equivalence

[Independent source/math proof](../research/FCC-Q15-legacy-stable-nearest-ae-equivalence/RESULT.md) shows the old and repaired Q15 JAX nearest-image maps disagree only on a null set of the full continuous configuration space. The corrected compact radial scalar/vector terms admit locally finite periodic Lipschitz extensions, so the reconstructed determinant-times-exponential wavefunction is in H¹ and agrees with the legacy representative a.e. For the same valid fixed finite parameters and usual periodic Coulomb Hamiltonian, the normalized ideal Rayleigh quadratic form is identical. This is a mathematical compatibility statement about the exact wavefunction; **not** proof of pointwise or finite-precision code/sampler or historical record correctness. Exact ties may be visited with nonzero machine probability. The independently verified generic repair remains appropriate while explicit source/version compatibility and actual derivative/energy/sampler checks are still needed. No new numerical test, reservation, scorer modification or entry push. Independent source/math review SHA a10f9e5ce3d34f894da2a67ea4fc17a4e469e94ec0227f6a5ef5914df3bd0727.
