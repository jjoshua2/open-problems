# Certified finite variational upper bounds

Independently verified **upper** bounds and deterministic restricted-subspace eigenvalue intervals on actual finite QMBL instances. These are not full Hilbert-space exact ground states, lower bounds, thermodynamic entries, or accepted QMBL records. This initial dedicated finite-upper index collects the newly verified deterministic restricted CI result; other existing finite proofs remain in their own research archives / physical-state register pending systematic migration, so this page is not yet exhaustive. See [lower-bound registry](CERTIFIED_LOWER_BOUNDS.md), [TDL registry](CERTIFIED_THERMODYNAMIC_BOUNDS.md) and [physical-state registry](CERTIFIED_PHYSICAL_STATE_RESULTS.md) separately.

| Actual instance | Independent rigorous physical/site upper | QMBL raw storage upper (total) | Method / reporting scope | Reported deterministic comparator (not independently remeasured) | Proof |
|---|---:|---:|---|---:|---|
| tV/square_64_P_32_1 | −46031047701/100000000000 | −46031047701/1562500000 = −29.45987052864 | 7745 explicit determinant restricted CI minimum certified total [−29.459870546113,−29.45987052864]; seven-decimal reported −29.4598705 total. Not exact full Hilbert min. | DMRG −29.38006427648373; stochastic exact CT-QMC −29.48192676807227±.0230126 (lower center). | [Author + independent proof](research/certified-spinless-tv-v1-ci-minimum/INDEPENDENT_AUDIT.md) |
| tV/square_64_P_32_1 historical | −285097013/625000000 | −29.1939341312 | Explicit normalized staggered Slater state, superseded own upper; no restricted solver claim. | HF −29.19393408 nominal. | [Prior exact proof](research/certified-spinless-tv-finite-domain-wall/INDEPENDENT_AUDIT.md) |

Do not use a certified upper as an exact floor or infer an actual physical phase. Any QMBL submission is separately reviewed by the maintainer. No upstream submission or acceptance here.
