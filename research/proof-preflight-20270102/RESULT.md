# Structural proof preflight: two actual procedural failures caught

The new [structural preflight](../../library/PROOF_PREFLIGHT.md) is a reusable read-only engineering screen, not an energy verifier. Run it after freezing a proof producer and before opening its one-shot proof clock; independently transcribe and review the source schema from each producer's real predicate. It cannot authorize execution or replace mathematical and independent proof validation.

## Verified tests

- All 13 standard-library synthetic tests passed, including independent replay and a direct `python3 -B library/test_proof_preflight.py` invocation.
- Read-only checks of the archived [Hchain39 terminal](../certified-Hchain39-minimal-STO-Fourier-Hardy-first-upper-terminal/RESULT.md) detected both module-level `q_gate` definitions (lines 129 and 220).
- Read-only checks of the archived [Hsheet3 terminal](../certified-Hsheet3-centroid-hydrogenic-fixed-dilation-first-upper-terminal/RESULT.md) correctly rejected the undeclared `coverage` field in both R=2.4 source twins only; R=1 and R=4 source twins passed the frozen structural schema.
- The independent reviewer also reproduced clean CLI rejection of same-file aliases and malformed decimal values, with a successful separate-file twin control. The full reviewed structural archival replay completed in about 0.3 seconds; this is not audited proof runtime or a speedup claim.
- Read-only replay did not import or run either historical scientific checker. Neither terminal claim was reopened, and no energy bound changed.

Source SHA-256: `5658e45e652770fc2eadf677b197db03df00ef6642d1bc18e7d761ba1061c1fd`.
Tests SHA-256: `d1f5cc255359e11e3e9779838d33c019ac47e9b51dd97c2ce07be742f75208b1`.
Documentation SHA-256: `cfd82d53a11e23f6d7590db6f5debf0652f31933477a3d16b765d0f6b2c8d879`.

Scope: direct module-body function/class duplicate detection and explicitly declared literal JSON key/type schemas with distinct byte-identical twins. No dynamic import/rebinding analysis, scientific arithmetic, automatic schema inference, hostile mutable-filesystem protection, or Git/source-custody verification.
