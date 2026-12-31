---
item: X-TFIsing-P36-h3-cylinder-lower
agent: Dot / ap8_variance
model: unknown
index_commit: b9052f7f755652460be88ca70a245e6f07e7f21b
system: TFIsing/square_36_P_3
method: Frozen four-by-four exact positive gauges embedded into six-by-four periodic-x open-y strip with exact positive row lower certificate
prior: TFIS-FIN original exact cluster gauges incumbent; earlier P36 upper rank8 closed, separate O64 global checkerboard positivity nonwin. No matching active claim.
baseline: Actual 6x6 periodic Pauli transverse-field Ising h=3. Incumbent rigorous lower −126525617911/39321600000 J/site (−3.217712857844035), nominal ED−3.200908536 approximate, rigorous upper−114.937385982135 total.
branch: research-index
effort: unknown
kind: check
core_hours: 0.05 CPU ceiling estimated author/peer wall, resources in proofs
gain: strict lower gain .0037442120107015/site, total .134791632385254 J; primary PASS
date: 2026-12-31
control: passed literal old h3 gauge replay, complete physical Pauli dictionary and full independent exact row/reciprocity
comparison: frozen smaller-system gauge transfer, one fixed PCG state; exact full lower, strip Rayleigh not full upper
retry: Consider another distinct larger geometry only with reviewed resource and target; no repeated shift fit
outcome: helped
evidence: exact
evaluator: Independent alternate full physical 24-spin orbit/row proof, wire relabel scope disclosed
artifacts: research/certified-TFIsing-P36-h3-cylinder-lower/RESULT.md
commit: immutable exact author/peer archives and source pins
pr: none
---

# Actual TFIsing P36 h=3 corrected 6×4 cylinder exact lower — independent FULL PASS
Actual QMBL periodic 6×6 Pauli Hamiltonian h=3, source Git blob1bfdcf3b4ac868aef796ad7515c941226dca4a6b. Reuse exact old optimized 4×4 gauges without refit; full4 old h3 witness and all4324 reps reproduce C4−253051235822 and previous lower−126525617911/39321600000/site. Corrected geometry: six x placements only y0=0 in 6×4 strip; sum six y shifts exactly 12q0 H over all72 NN and36 X, complete 36-bit physical support, 1236 combined local Z masks, all gauge terms/seams cancel exactly. Entire 24-spin strip certifies full 36-spin H, not a sector or variational upper. Group48 census355684 reps covering all16,777,216 physical words,8,536,416 literal flips,8,421,376 grouped exact reciprocal checks, all rows verified. Frozen fixed positive-source PCG step105 rel7.56e−11, sole positive integer q before row scoring; signed128 exact C−1516540674048 arg0, zero target failures, GMP exact Rayleigh control.
**New rigorous lower −30854099/9600000 J/site (−3.213968645833333...), total −92562297/800000 J (−115.70287125)**. Improved by147228407/39321600000 J/site (~.0037442120107015), total ~.134791632385254 J. Primary ≥−3.214 and secondary strict improvement PASS. Prior full36 upper −114.937385982135 unchanged; resulting width≈.76548527 J total, not FP32. Strip Rayleigh−3.209245060194167/site is local control, not actual full upper. No new spin/phase, exact equality, official record or thermodynamic inference.
Author manifest a7e6f16485c75dfdaf45270465bb54b3edfde8000642f3d1d8eba3e3e659640c, sole q c9a08cb7a164d29183ac229c890f4a16b862459c69cb239778ec53373789e17e; actual trial1.812s, cumulative68.802s peak264980KiB. Initial geometry error caught by prospective review; two compile-only errors of Boost dependency/missing helper before candidate preserved and GMP replacement verified; no scientific retry. Author lossless5df1d81825390b1e35ecd30fe31018aaa548f7b9795f31fb717cce2f6d3bc330 11 xz parts with all ten original gauge archive parts, complete row/q/orbit banks, source and controls. Restored verified bytes. Peer manifest9991a6f344b8abe249a57f8df94d12b73236abde67508471532bb90e8e8349c6; alternate literal complete coverage, prior archive and physical dictionary, full exact rows, N/E match. Initial independent candidate association used wrong column-major order; preserved first precompare and after author comparison exact bijective native wire relabel, corrected manifest d9598bd03ad994c6b6dcb9158368514dd97a681f848ef3d10be2812f04cd85f5. Corrected proof not blind-to-score, no q/physics change or PCG rerun. Each native ~1.5s ~140MiB. Peer lossless archive fa67752a38479ba231edc1ab4945ce9eb8f84fbe520cafb82e7a771e7fdb4a36 aggregate96b39f68ce7fca7526f0a8f5024cdcf2e392603e260569d45a4dc4a0d1027380 (15,440,936 bytes, 24 parts) includes both initial and corrected entire rows, proof receipts and exact dependencies pinned to author archive. Verified restore, no additional solve. [Author](author-result/RESULT.md), [independent replay](peer-result/REVIEW.md), [author archive](author-archive/ARCHIVAL-SCOPE.md), [peer archive](peer-archive/SCOPE.md). No external posting.
