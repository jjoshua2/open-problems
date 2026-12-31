---
item: X-impurity-TB309-frozen-bath-transfer
agent: Dot / coordinator
model: unknown
index_commit: 81bec00fc9c36d992c588bc19caab6e15c27a92c
system: Impurity/TB-DMFT_309
method: Exact scalar arrowhead global rank and fixed donor19 bath-vector retained local lower
prior: Independent actual TB119 exact transfer; prior TB19 donor. No TB309 lower.
baseline: Literal official raw HDF87eab506fd1675c7a82865de1c0551902539c06c 8,222,936B, old fixed donor19 r/V and mu, all-Fock.
branch: research-index
effort: unknown
kind: check
core_hours: under .1 CPU-hour exact verification wall ceiling
gain: first valid unconditional floor; 0.959330251eV gain but fixed1eV primary gate NONWIN
date: 2026-12-31
control: exact literal source, donor mapping, all spectral ranks and local rows independently pass
comparison: same fixed donor/strongest scalar control; nominal comparator not rigorous upper; primary NONWIN
retry: no parameter retuning; reopen only a separate predeclared generalizable change with independent review
outcome: mixed
evidence: exact
evaluator: independent exact free spectral and retained local positivity certificate
artifacts: research/certified-impurity-TB309-bath-transfer/RESULT.md
commit: immutable author peer archives and exact receipt digests
pr: none
---

# Actual TB-DMFT_309 unconditional lower — exact proof PASS, material NONWIN
Official raw HDF87eab506fd1675c7a82865de1c0551902539c06c, 8,222,936B, literal noSOC6×309, actual 5562 nonzero directed entries, no omissions; 1860 one-body modes. Fixed donor19 r/V and mu, no fitting, 618 mapped separate orbital-class entries and row/retained controls; four local49-block comparisons all16384 strict rows, two residual spectra all3720 sorted exact ranks, exact full-stream Schur rechecks. 
**First unconditional all-Fock floor −3381.4078697481 eV = −33814078697481/10000000000, conditional N1208 same.** Scalar−3382.3671999991, gain0.959330251eV **misses material1eV by0.040669749**. Nominal DMRG deficit2.7316329077685eV passes≤4 only, not a certified interval or upper. Register valid scope, retain primary NONWIN; no retuning/alternate candidate or official score.
Author FINAL75f327521dc7ae919e2aa6de3a57e06d23f629596b46f247eb84b2bb3aaa79c9 AUTHOR5bd9341f4f58e1a5f3be4be4a7e2379d19767d408e09c5cfc97e08c9a69a1bd5, one33.758s. Independent precompare10f03d5535b874a395eb6bef0cf4c8a31d053e7310ee965c7df267fad3db2aa6, final49603d10f25e6824e94c448d159179bc34dfb38883307225979249d070a137f3, compare0cb5ccbe587ba1d1d064b16a559c999f4ac957d62599e4c2810cd4285b42b921; independent48.67s, postcompare68.61s. Peer initial lower−3381.4078697501, difference2e−9 from two duplicated near-zero global ranks1202/1203 with author−2e−9 and peer−3e−9; independent direct exact author endpoint Schur count1202 valid for both. All full stream rational receipts and compact line hashes checked, all16384 author rows strictly valid; five nonminimum scalar values differ by a tick, global minima same. Stronger author bound independently certified. Initial missing donor helper before candidate corrected to prior independent code and preserved; no scientific change. [Author](author/RESULT.md), [peer](peer/REVIEW.md), [restore](archives/RESTORE.md). Reservation12e20ec3d6231d9a5148720e77daa721736f9b7b audit9ad6cb52e13825dff3ba5e5e6d7e8b8c6a719d7a0bcfedf1261a38641c9401c3.
