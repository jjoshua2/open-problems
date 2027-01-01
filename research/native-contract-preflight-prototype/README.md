# Native-interface preflight prototype (opt-in, not integration-qualified)

Repeated implementation-invalid proof attempts exposed a reusable engineering problem: an independently checked mathematical proof can still fail on its producer/consumer format. Examples include an authenticated Python bytes literal rejected as text, Unicode minus in a pinned signed table, a native rational represented as scaled integers rather than a fraction string, and separate native versus local manifest namespaces.

This prototype checks exact trusted source/contract/role pins, native source structural metadata, and a separately specified ordered case roster. Its synthetic toy ingress and runner demonstrate how to exercise the *same* parser path using unrelated tests, with actual observed native exit/rejection reason and exact stdout/stderr hashes instead of a claimed PASS. The metadata-only receipt verifier is separate from execution. A production checker must explicitly bind its own real import-safe ingress and loaded dependencies; the illustrative toy ingress does not qualify another checker.

## What was actually tested

- Independent static source/design review passed.
- The 12 standard-library unit tests passed (native exit zero).
- `--check-only` passed for four exact source files and 35 **declared**, not executed, synthetic fixture cases (five expected accepts, 30 exact rejections).
- The toy-only external OS isolation capability probe failed before entry: the platform denied the network namespace's NETLINK_ROUTE socket. No native fixture cases were executed; no runtime evidence manifest or verification receipt exists. Do not fabricate a sandbox attestation or use a nonisolated fallback. Full integration is **HOLD** pending a suitable separately authorized and independently verified environment.

This is an opt-in experimental artifact, not part of the active verifier or research policy. No AGENTS change, production adoption, actual proof admission, physical witness values or proof endpoint are claimed.

## Reproduce the verified static checks

Copy the six-file `toy` directory into a clean local directory; leave the test script outside the exact toy inventory. With one CPU, 128 MiB address-space limit and a 20-second timeout, use:

```sh
python -I -B test_preflight.py ./toy
python -I -B ./toy/preflight.py --root ./toy --contract-sha 7031b086582305186e1c22c057d0be07363c005b2b089a6b77af45cee85fd016 --roles-sha 18dbe8077a44c36aeb069c1160f5f8c290861bde5dbe61471a69a59678189aa8 --check-only
```

In an independently verified toy-only no-network/no-physical-data OS sandbox, the pinned `--run` may later record real native subprocess transcripts and a separate `--verify-receipt` can bind the externally trusted receipt hashes. Do not run either based on a self-attested sandbox claim. Consult `DESIGN.md` and exact CLI source for required contract, roles and trusted sandbox review fields. Do not reuse previous timing as physical capacity evidence.

[Independent design review](DESIGN-REVIEW.md), [independent observed terminal review](independent-terminal/REVIEW.md), actual [static and unit receipts](static_receipts/) and [failed capability probe](isolation_probe/). The bounded prototype is intentionally in research until actual integration and independent receipt verification pass.
