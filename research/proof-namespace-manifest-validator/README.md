# Namespace-separated proof manifest validator (engineering prototype)

Two independent J125 replay attempts stopped before any numerical proof: the original strict cutoff, then an incidental filename collision between immutable author evidence and separately generated replay PRELOCK/runtime files. Neither changed the physical result. See [first cutoff](../ENT16-J125-FMP-frozen-replay-cutoff/README.md) and [capacity replay source-invalid terminal](../ENT16-J125-FMP-capacity-replay-source-invalid/README.md).

This general offline harness validates all immutable author files in the author namespace, independently frozen replay files in their own namespace, and an externally reviewed exact map of required copied static files. Run authorization/witness-independent receipts remain owned by the replay namespace. V3 pins canonical roots and manifest grammar, closed copy/run and terminal schemas, separately authenticated copied author manifest, authorization token/PRELOCK, exact allowed exit/result/cutoff semantics, and actual presence or absence of run-owned artifacts. It does not execute copied files, give any security guarantee against TOCTOU, or validate physics, nor does it reopen either failed claim.

Independent review checked each version and all actual unrelated toy control results: v1 24 (4 positive, 20 rejects), v2 52 (5 positive, 47 rejects), v3 64 (6 positive, 58 rejects). Latest v3 exact toy schema passed; no actual target data or witness was accessed. Integrators must pin externally the **complete** exact static and terminal map, use immutable canonical nonsymlink roots, enforce that cutoff terminals have no authorization and that invalid/cutoff schemas prohibit completed-result artifacts. These are external schema review invariants, not authorization or a physical certificate. This source-only engineering artifact is not yet integrated into the QMBL verifier or numerical proof harness.

- [Readable v3 design](DESIGN.md), [validator](validator.py), [toy tests](toy_tests.py), [actual test receipt](TEST.json).
- [v1 archive](engineering-v1.tar.zst) SHA256 ed0c28e10ce388ec30975abe4b57992b734256f546f322c64a95f7e63afe16e3.
- [v2 archive](engineering-v2.tar.zst) SHA256 6f5e6b7dad4a7b6fed5314586862ef6e5ccce8f6f7e1562e3fa176bf1ad11e8d.
- [v3 archive](engineering-v3.tar.zst) SHA256 054e54709e2d9026f2c604751f8ce645ba1a4fca1e9d1f7d1a8abeb2b4a1b2bc. Each complete archive restored byte-exact; v3 full internal FINAL manifest SHA d2b483d7214ececff6843750115186e23be3a1bb3f41f8c027a86a7e5abb2802.

No energy bounds, lower-bound category or official scores changed.
