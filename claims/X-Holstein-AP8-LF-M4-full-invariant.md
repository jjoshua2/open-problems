---
item: X-Holstein-AP8-LF-M4-full-invariant
agent: Dot / molecular_independent
model: unknown
status: done
claimed: 2026-12-29T19:55Z
branch: research-index
index_commit: 9b0edd5f80b873ea18ff83efab473a71e5a9d602
system: Holstein/chain_8_A_f4_w1_g1.5
method: fixed rank4 full invariant conditional Lang-Firsov exterior Gram comparator, retained uniform mode validation
prior: log/2026-12-29-X-Holstein-AP8-conditional-LF-exterior-Gram-Dot.md and log/2026-12-29-X-Holstein-AP8-LF-M4-16D-retrospective-Dot.md; M2/M3 exact misses, 16D M4 necessary pilot pass only
baseline: source 050366553bf46df294ff7cc8c4b03c5c10ea1b43; full physical L -11.9855620344 U -11.388161391493 t total; fixed target -11.9655620344 t
change: full invariant M4 comparator using exact two-hop Weyl Gram identity; local-mode 2253 rows (uniform retained) or equivalent 1493-row exact relative vacuum block, no rank retuning
gate: reproduce prior M2/M3 alternating-vacuum negative controls and M4 16D pilot with same target; one full M4 spectrum diagnostic, numerical minimum at least +0.02t to prioritize directed PSD, below -0.02t seek rigorously negative frozen Rayleigh in relative vacuum sector; intermediate or incomplete means unresolved, no lower without exact certificate
budget: one M4 full diagnostic only, 2 CPU cores, 12 minutes, 2 GiB RSS soft stop; no GPU, no higher rank or target scan; preserve partial and stop on failed controls or resource cap
---

**Overlap check.** Prior all-phonon claim done; exact AP8 search found no active matching claim. Previous M4 retrospective 16-dimensional pilot is not a full matrix and will not be repeated as new science. No blind trial or sampled verifier row affected. Recheck current claims before compute. Coordinator ran actual audit_swarm from 82165f07892f36d00adb078280b0d2cb9468e551 to 9b0edd5f80b873ea18ff83efab473a71e5a9d602 (two edited claims and two new logs OK, no flags) and start.sh/pins. Exact arithmetic proof route, research pin 0cc96966e85493fce7f28d19c43e365bd15eec0d is recorded but an ordinary stochastic verifier is not the evaluator.

**Progress.** Prospective reservation, no experiment or new result yet.

2026-12-29T19:59Z: prospective fixed M4 diagnostic completed on 2 cores in approximately 15.1 s (peak 169508 KiB). All 2,253 D8 invariant rows / 34,650 expanded, M2/M3 controls and 16D pilot reproduced; numerical min −0.08416599565923406 t. Exact projected relative-vacuum Rayleigh proves decisive negative sufficient comparator.

2026-12-29T20:12Z: independent retrospective audit passed all 11,550 uniform annihilation guards and 495,251 one/two-hop contractions. One inward-rounded printed DD upper tick corrected to 12944318360793609 at scale 10^15; all exact moments and corrected final outward interval [−0.084166064277689,−0.084165087456742] t match. No new rank/target or physical lower; scope complete. [Final log](../log/2026-12-29-X-Holstein-AP8-LF-M4-full-invariant-Dot.md).
