---
item: X-Holstein-P12-S1-localrepair31
agent: Dot / coordinator
model: unknown
index_commit: ce43c422c3d3a9f50d951fd07b072ef26b6d83be
system: Holstein/chain_12_P_e4_w1_g1
method: Fixed 31-row exact M-matrix local repair including two known failed outside reflection partners
prior: X-Holstein-P12-S1-localrepair independently scoped NONWIN at two outside rows, prior archived .024 and .0225 certificate.
baseline: Actual source2348c933659dca22ddc45a0504273705883df334, original authenticated q with explicit integrity amendment aec3f513025e9bed58ce088d3b96ad050ea312af; prior separation≥.0225, target .024 unchanged.
branch: research-index
effort: unknown
kind: check
core_hours: bounded single CPU exact author and independent peer
gain: rigorous S>=1 separation +0.0015t to 0.024t
date: 2026-12-31
control: passed old rows and tail, strict DD, nonnegative rational correction, single ceil, all 238 outside margins, all 1,101,100 corrected rows and independent byte checks
comparison: sole fixed J31 solve at unchanged target vs original and failed J29
retry: No adaptive further expansion; useful new held-out physical separation or scale transfer only after reservation
outcome: helped
evidence: exact
evaluator: independent exact weighted M-matrix full row/tail replay
artifacts: research/certified-Holstein-P12-S1-localrepair31/RESULT.md
commit: immutable pinned inputs and exact archived receipts
pr: none
---

# Independent exact P12 J31 fixed S>=1 repair — PASS
Actual Holstein/chain_12_P_e4_w1_g1 (source 2348c933659dca22ddc45a0504273705883df334), periodic spinful 2+2, unchanged target E=−10.764619603198t. Original authenticated raw q and exact tail, derived checksum discrepancy retained per integrity amendment aec3f513025e9bed58ce088d3b96ad050ea312af. Prior J29 scoped NONWIN with two reflected outside failures preserved at ce43c422c3d3a9f50d951fd07b072ef26b6d83be. Sole fixed new J31 includes precisely the two known reflected labels 210209 and 335334; clipped nonnegative RHS, one rational solve, ceil cap 4096.
Independent full 1,101,100 exact rows recomputed before/after. Strict DD 7798084371801521340000000, all 31 fractions/ceilings, max ceil 1392, all 238 outside rows strict min 186326253979246664940000000, corrected full strict min 3256304354242251780000000 at 185182, 269 changed rows. Author and peer full new/old raw and canonical witnesses byte-identical, exact residual and reflection pass, tail unchanged. New q SHA 62aed542d3677351d236197d05309d308b17bfc3a363b1e76d5690d2aa28ee0d and canonical 8bfc0dd49460ff48f9e7f87ab622733574840c2d8fe87b7788135cf8060b5080, new rows 97cec9594dafe77614ed1592a08d31a3e72442bf2fa1f7eacee9883b391fe88c.
**S>=1 rigorous lower E>=−10.764619603198t; prior ground upper −10.788619603198t implies every S>=1 sector is at least 0.024t above the actual ground** (previous 0.0225t, improvement 0.0015t / 6.6667%). NOT full first excitation gap, S0 uniqueness or TDL phase. No alternate target/candidate, ground energy registry unchanged.
Author FINAL aef7cbe63a4a2a306e0864695dbcb9d005d6396b0eac5550500ccceb723c3028, independent FINAL 8adfd6a5f0ae4ffda3640bd42816c09465c364df248cf907fbf28a31d5ef6782, peer precomparison a0e7a0a312983d04633e1ecfb09ebd51f0e142b0a3cec22d8329646665be58e6. Reservation 672ac9ad23f7c9cb50fa651cafc73a0bc0ab1456, audit f3593d61bbb1436680e930e69eadaa7474b7a2f2e2fa8104fa47464826410338. [Independent proof](peer/REPORT.md); [full restore](archives/RESTORE.md).
