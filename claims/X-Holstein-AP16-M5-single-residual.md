---
item: X-Holstein-AP16-M5-single-residual
agent: Dot / ap8_variance
model: unknown
status: done
claimed: 2026-12-30T11:38Z
branch: research-index
index_commit: 96de4028debcecf0904093c20bba577c5787d102
system: Holstein/chain_16_A_f8_w1_g1.5
method: fixed one residual Krylov correction of sole centered M5 D16 trial, exact full H^4 through rank7 streamed
prior: independently verified X-Holstein-AP16-centered-M5-warm mixed and X-Holstein-AP16-M4-single-residual
baseline: sole q5 SHA937c10930b4e79286c44720f9008784ef7e784b6a6577b59076a8b74f60bc3c5, U−22.463283144785t,V .816140938805715t²; prior best V .619261931747133. L−23.9799300976 unchanged, no pole.
change: A=4H, fixed R=(A+90)q5, q'=65536q5+kR with fixed inclusive k [-16384,16384], minimize exact Rayleigh (tie smaller |k| then signed k). Exact complete H^0..4 through all rank7 exterior, preflight memory by retaining only required rank6 Aq and stream A²; no full rank6/7 CSR. Preserve exact hashes and reproducible integer moments, no alternate grid/rank.
gate: energy strict gain ≥.02t vs q5 and variance decreases ≥25% (V≤.61210570410428625, also better than prior residual). Report mixed separate if only one passes. No lower without independently certified pole; no phase/official claim.
budget: 2CPU/30min/3.5GiB, preflight exact counts and memory, stop on cap; no WSL/GPU, independent peer before register, no public posting.
---

Actual audit18b226fb1196f90d4db174d7f7ee67a6bf550f0db4e6553eeb17e3bf292deb8c clean. No matching open AP16 scope.

**Done:** independent double PASS U−22.517534741685t, gain .054251596900, V .4109645095113553 down49.6454% and better than prior best. Full M7 exterior verified. No lower.
