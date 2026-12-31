---
item: X-J1J2-P16-j05-singlet-precision
agent: Dot / ap8_variance
model: unknown
index_commit: be2dea70443e336f79c9346a9ff144a3ee4fe3be
system: J1J2/square_16_P_0.5
method: Exact frozen opposite-swap singlet moments and verified inherited poles for Temple precision transfer
prior: Existing exact .5 ground and first singlet identities, broad intervals. Distinct from .25 triplet precision and .55/.65/.8.
baseline: Actual periodic4x4 J2/J1=1/2, physical S·S J vs QMBL Pauli total4×. Exact archived A107/B92 pure S0 opposite swap integer trials. Old ground width .010076648606 J, first .010014412563 J, gap .020091061169 J. Inherited global second M0 pole−8.149 and B complement−8.128 physical J.
branch: research-index
effort: unknown
kind: check
core_hours: 0.1392 CPU ceiling author+peer wall mostly retrieval
gain: ground width2e-15 J sole material/stretch PASS; first .002136579420255 J strict lower width; gap .002136579420257
date: 2026-12-30
control: passed exact full39 archived and actual Q/M/R Gram, literal moments and Temple
comparison: mixed ground PASS and paired target NONWIN; first residual larger, no refit
retry: Distinct B residual/Krylov refinement with retained pole, independently reviewed and reserved; no further ground polishing
outcome: mixed
evidence: exact
evaluator: Independent alternate all39 exact PSD matrix/serialized factor verification and literal exact H80 moments
artifacts: research/certified-J1J2-P16-j05-singlet-precision/RESULT.md
commit: immutable source, all actual Q/M/R and exact author/peer proofs
pr: none
---

# Actual J1J2 P16 j=1/2 exact precision transfer — proof PASS, mixed precision
Literal 4×4 periodic J1−J2, physical S·S J (QMBL Pauli total=4×physical total). Archived A107 ground and B92 first singlet opposite-swap pure-spin integer q, inherited exact all36 M0 symmetry blocks and39 PSD cuts, global second pole−8.149, B complement−8.128 J. Both fixed small A-L0 and heavy C2-10 timing guard pass. Full39 archived PSD exact replay 1,105,577 triangular entries (27 weighted/12 direct), all actual 117 Q/M/R arrays serialized during original verification, complete independent alternate reconstruction and signed Gram exact residual for every entry. Exact S+ norm zero for A/B, opposite swap, zero cross; all12870 physical words each, H80 and H² exact. No refit or new pole.
Ground E0 **[−8.457923351394848,−8.457923351394846] J** width2e−15, unique physical-total binary32 0xc10753a7; ground primary/stretch/secondary PASS. First singlet E1 **[−8.141122166858154,−8.138985587437899] J**, width.002136579420255 (~78.67% closure), full gap **[.316801184536692,.318937763956949] J**, width.002136579420257 (~89.37% closure); peer direct rational gap upper tighter one tick .318937763956948, common conservative author interval retained. B and gap strict improvement but both material/FP32, paired primary/stretch NONWIN. A variance~3.33535e−16 J², B~2.34716e−5 J²: next precision bottleneck is B residual with fixed inherited pole, not ground precision. No unique binary64 claim. Prior unique S0 A1 k0 ground and S0 B1 k0 first unchanged. No new physical state identity, phase, ED novelty or official record.
Exact ground lower L=−1290250644640703110519748/152549342319107208078539 and upper U=−4176604451605811629948/493809683309204125889. New lower rigorous improvement; same prior exact q Rayleigh tighter evaluation, not better variational family. [Author result](author/result/result.json), [peer score](independent/score.json).
Author6128689e876f70489f0debbc8541a29dcc30ee33a38ca0f0556301ac963f2b50,246.87s mostly archive retrieval, peak148232KiB. Independent3a4b082136d313aabe70ec3b5816df05314a0822c3339cadc77cf20609835266 precompare eef2eee425426144bb4d04361704dcd23e2e26cb8a5b235f3e5357a976efa65a,3.627s peak210740KiB, min3873332KiB. All complete old PSD and actual factor checks, full physical q/Hq/moments identical. Author compact6143025e5df2b31230f8b44c23199eff3e57e582ae4c7577dd50a225fc13485a eight parts (4,910,508 compressed bytes) [scope and restoration](author/ARCHIVAL-SCOPE.md);59 raw immutable source blob receipts, all39 actual replay outputs,117 exact Q/M/R arrays22,111,540 bytes, full q/Hq and moments restored and hash-verified. Peer whole source and exact rows/receipts stored. No external edit.
