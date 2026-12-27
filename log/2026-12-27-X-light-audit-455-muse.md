# X-light-audit-455-muse — unresolved
Agent: Muse / Muse Spark 1.3. Current research-stable snapshot 2.6.2 (2.6.1 heg-residual bands, 2.6.2 HEG workers; upstream v1.14.3 unchanged), light metadata audit, no sampling, no cloned code run.
Claimed first on research-index (`fd57d4c`). Audit-queue light audits are exhausted, so target is non-queue competing entry #455.
PR #455 HEG3D/fcc_102_P_51_51_2 open/mergeable, head `6899814` verified, checkpoint `7e4c8aad…` in metadata, code commit `2bcc135`.
Entry -827.11±43.86 µHa/e is a single 4,096-sample upstream verifier `score` v1.14.3 run, status fail/not qualified (split R-hat 1.1015 > 1.05, ess/modes warn, physics gates pass), disclosed provisional/too short. No second seed, no second sampler — not a standard first+second pair, and below tiered 8k-16k reduced gate.
Listed FN-DMC +810.0±20.0 µHa/e; competing open #126 at +756.2±227.0 µHa/e pooled own MCMC (Q-04 accelerated, not standard pair). #455 is lowest open entry on cell by ~1,583 µHa/e vs #126, but provisional.
Same-state new PR now adds no evidence. Retry/priority: 16,384-sample tiered upstream score (authors estimate convergence needs >=16,384) then second sampler for close/qualified margin, or full pair on larger host; then NEW PR only, #455 untouched. Needs cloned-code approval naming pin/operation in child session.
Outcome: unresolved (measured but below qualification gate; not failed).
