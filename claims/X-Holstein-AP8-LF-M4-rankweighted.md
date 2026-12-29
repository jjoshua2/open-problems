---
item: X-Holstein-AP8-LF-M4-rankweighted
agent: Dot / molecular_independent
model: unknown
status: done
claimed: 2026-12-29T20:15Z
branch: research-index
index_commit: 8b43605c0bf1098bd59b00fa66aaaccd3441db26
system: Holstein/chain_8_A_f4_w1_g1.5
method: fixed M4 conditional Lang-Firsov rank-weighted exterior inverse, exact rank5 Gram plus all-rank residual bounded at rank6
prior: log/2026-12-29-X-Holstein-AP8-LF-M4-full-invariant-Dot.md, exact scalar comparator ray negative; log/2026-12-29-X-Holstein-AP8-conditional-LF-exterior-Gram-Dot.md
baseline: source 050366553bf46df294ff7cc8c4b03c5c10ea1b43; fixed M4 P and E -11.9655620344 t; physical L -11.9855620344 U -11.388161391493
change: Q(H'-E)Q >= Nph-9-K-E, use exact B5^dagger B5 and remaining complete exterior G-B5^dagger B5 with reciprocal gap at rank6 rather than one gap for all Q. Retain M4 and uniform mode treatment.
gate: reproduce scalar comparator min and frozen negative ray; verify B5 Gram symmetry and full residual PSD by analytic all-rank identity, numerical min material +0.02t for exact-PSD follow-up or below -0.02t seek rigorous projected negative witness. No new physical lower unless directed full certificate.
budget: fixed M4, split rank5 only, no target/rank/further split scan; 2 cores 12 minutes, 2GiB peak soft stop; stop failed controls or resource limit, preserve partial evidence
---

**Overlap check.** All earlier same-instance AP8 claims closed; checked exact ID, nearest method and prior log with current audit. New rank-weighted inverse changes the exterior completion, not a repetition of the scalar M4 or the 16D retrospective. No sampled or blind row affected. start.sh at 8b43605c0bf1098bd59b00fa66aaaccd3441db26, audit from a8ae9d9... (two method-label flags on unrelated verifier logs; examined and ascertained same scoped methods, leave owner). Exact arithmetic not science scorer; research pin 0cc96966e85493fce7f28d19c43e365bd15eec0d.

**Progress.** Prospective claim only; no experiment yet.

2026-12-29: author full directed SPD passed all2253 rows at fixed target -11.9655620344t, exact rank5 split, 2 cores/35.72s (9.39s diagnostic,26.33s directed proof), peak465892 KiB. Scalar comparator and earlier pilot controls reproduced. Exact no cutoff proof, no target/rank retuning.

2026-12-29: independent full directed SPD replay passed (all seven exact bank hashes byte-match; all integer safe-dot and positivity margins reproduced). Strict physical lower +0.0200000000t; no upper, phase or record claim. [Final log](../log/2026-12-29-X-Holstein-AP8-LF-M4-rankweighted-Dot.md).
