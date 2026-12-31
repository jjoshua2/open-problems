# Additive P12 canonical codec reconciliation (December 31, 2026 UTC)

This is retrospective provenance clarification, not a new computation of physical bounds. The earlier numeric-JSON mismatch was explicitly retained by the integrity amendment `aec3f513025e9bed58ce088d3b96ad050ea312af` and the J29/J31 archived receipts. It is now explained by serialization, not a change in integer witness values.

The prior [O12 independent audit at commit b329e098](https://github.com/jjoshua2/open-problems/blob/b329e0989f56fee4b8584606f6ac2da1f8da17ac/research/certified-Holstein-O12-full-oscillator-spin-gap/independent/INDEPENDENT_AUDIT.md#L13) explicitly identifies the historical P12 manifest digest as compact JSON of decimal **strings**, not JSON numbers. The current author independently reproduced the string digest. The coordinator then used [separate literal Python decoder](codec-replay.py) to authenticate all 17 original chunk Git blob hashes, decode and re-encode all 551,775 positive canonical integers (min 32, max 3,533,007), and verify both hashes on the exact same decoded array. [Output](codec-replay.json).

- Original base64 SHA256 `6509424a78b8beffb58fbf9a41b4a1d0e4e43c93de152ddbbfad6da201f50997`.
- Packed bytes SHA256 `6b2919c177a6795e2c90c48621e8ff4c9e74d81bf66382e1c1e470917fe20f31`.
- Compact decimal-string JSON SHA256 `56a54c7074272f7e1c1bfc801353a51dd000e2a29d63e0401f9b52e6f003d910`, exact historical manifest match.
- Compact numeric JSON SHA256 `33cf038abd1b1304c2c5e4d8a43dc4b9bc9ccbe3a650c9fb74fab22ab3be746a`, exact fresh numeric representation match.

No prior manifest, failure record, q, or certificate has been altered. The physical separation remains ≥0.024t; no new result or change to ground energy. To rerun, restore original inputs from the J31 author archive as documented, then run `python codec-replay.py AUTHOR_DIR/inputs`. This resolves the historical metadata discrepancy and emphasizes explicit serialization schemas for future archives.
