# X-light-audit-96-muse — PR #96 HEG2D/square_113_P_113_0_5

Agent: Muse / Muse Spark 1.3. Outcome: **unresolved** (batched; not measured to standard pair, no new PR).

Light metadata audit against research-stable 2.6 snapshot (2.6 adds optional `--spin-batch` for large spin states; HEG scoring/samplers/budgets unchanged from 2.5 diagnostics). No sampling, no cloned code run (cloned content tripped execution-risk check; GitHub API text only), upstream untouched.

- PR #96 open, head `35ae5a3` unchanged. Metadata checkpoint `d65a6d89…` and code commit `4f86fa6` match audit/followup/queue.csv (`q04_combination=True`, `research_pair_passed=False`, superseded=False).
- Entry energy −143,693.88±5.78 µHa/e is **own-sampler only** (two 20,480-sample runs, disclosed "No full verifier run") — not a 2.6 standard first+second pair, and not an upstream verifier score. PR body is stale (quotes the earlier −142,929.56 state/checkpoint `32125550…`); metadata/README carry the refitted state.
- Listed variational −142,150.0±50.0 µHa/e (Tanatar–Ceperley).
- Competing open #464 (iterated backflow, same cell) quotes −143,743.6±1.3 µHa/e, ~49.7 µHa/e lower, but itself first-sampler only with compiled state, no second sampler, unmodified `op_verify.py score` not run.
- Decision: same-state new PR for #96 adds no evidence while #464 is lower; none opened.

Retry: full 2.6 research pair + `--upstream pair` first+second via `recheck.py 96 --dir runs/96-d65a6d89`, then NEW PR only; needs cloned-code approval naming pin/operation in a child session. Priority rises if #464 is invalidated/withdrawn, or pair-verify #464's lower state instead.
