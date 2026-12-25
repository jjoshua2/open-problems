# Conditional entropy triangle/path past-shield transfer: kagome and Shastry–Sutherland

Independently audited extension of [Markov conditional-entropy shields](../conditional-entropy-markov-shields), credited Poulin–Hastings MED arXiv:1012.2050. Uses full-rank rational reference conditional log inequalities, exact site-order/edge-orbit incidence, explicit paid residuals. No approximate omission, no new whole-state solver or energy record.

- [Author proof, exact source and negative controls](AUTHOR_PROOF.md)
- [Independent audit](INDEPENDENT_AUDIT.md): direct site-label finite geometry, alternative exact swap-matrix marginals, independent outward 80-term log and strict inequalities, checked prior strongest/3-spin comparisons.
- [Author archive](proof.tar.gz.b64), decoded SHA256 `4c8b5434c9c1997cca75a8c3a083865e858eff3a9069cffe80791ba777737d7c`, original Git binary `74265e588740998185e2798cacc169212cb25b28`.
- [Independent audit archive](independent-audit.tar.gz.b64), decoded SHA256 `e3632360cd1fed4abcf15c7bab4ffd0bfc9b98cef2fdb43e5439091957d158a6`, Git binary `641e5248c0f03d394625fc518a15c625ac81d91c`.

Decode each using `base64 -d file.tar.gz.b64 > file.tar.gz`, verify SHA256, extract. Author exact transfer.py and geometry.py fresh logs byte-identical. Independent audit scripts replay from extracted author directory's parent; prior comparator script needs original predecessor proof directory as documented. Official current+pin raw JSON exact and license included.

- Actual spin½ kagome: arbitrary ≤7-producible class excluded for compatible limiting Gibbs states at kBT/J≤**.011922985**, versus prior max12 .011389 (+4.69%), matched unconditioned3 .009073356. Triangle/path conditional shields max3, exact nonedge h/4 paid. Pair-replaced path .011350862 nonwin retained.
- Actual spin½ Shastry–Sutherland g=.8,Jd=1: arbitrary ≤6-producible excluded at kBT/Jd≤**.012516410**, versus prior max12 .011907228 (+5.12%), matched3 .009899314. Exact separate side/dimer coefficients, positive dimer residual δ/8 paid. Finite seam correction explicit; prior 8×8 upper only appropriate compatible cells. Kagome finite examples conditional on actual same finite upper, not automatically inferred from TDL.

Both prior unrestricted energy intervals unchanged. These entanglement-depth lower guarantees are not actual transition temperatures or phase classifications. Conditional mixture weights are separate energy convexity results, not generic entanglement measures. Local frozen design after scalar choice but before exact tests, not externally timestamped. Original author timing ~.444+17.414s observed, not a universal performance guarantee.
