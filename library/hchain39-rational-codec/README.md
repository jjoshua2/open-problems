# Hchain39 fixed-width rational evidence codec

**Qualification: independent synthetic PASS; no scientific result or new energy bound.** This narrowly scoped, standard-library-only codec addresses the 32 KiB proof-row storage gate encountered during [the prior Hchain39 recovery](../../research/certified-Hchain39-minimal-STO-Fourier-Hardy-namespace-recovery-first-upper-terminal/RESULT.md). It is a lossless representation of complete canonical rational proof rows, not a compressor that discards precision, a physics evaluator, or a relaxation of the admission limits.

The fixed layout gives a symbolic wire ceiling of 23,800 bytes (including metadata), below the unchanged 32,768-byte row limit. Independently fabricated maximum-width examples roundtrip byte-for-byte: 43,568 → 22,788 and 43,832 → 23,052 bytes. All 11 tests and 48 extra shape combinations passed an independent manual wire encoder/decoder comparison. These artificial values are not measurements of the failed historical row or actual target proofs.

## Reproduce the engineering checks

```sh
cd library/hchain39-rational-codec
python3 -B test_hchain39_rational_codec.py
python3 -c 'import json; print(json.dumps({"s":open("hchain39_rational_codec.py").read(),"t":open("test_hchain39_rational_codec.py").read()}))' | python3 -I -B independent_wire_audit.py
```

The independent audit needs Linux CPU affinity and resource-limit support; it runs the fabricated tests with a 10-second alarm and 128 MiB address-space cap.

- [Wire format and qualification](QUALIFICATION.md)
- [Independent review](INDEPENDENT-REVIEW.md)
- [Author test log](AUTHOR-TEST.log) and [independent test log](INDEPENDENT-TEST.log)

Future integration requires a fresh claim and distinct independent full scientific proofs. Preserve original models, exact mathematics, source pins, resource gates, complete evidence and independent audits. The legacy JSON may be reconstructed in bounded memory (128 KiB), but must be exact canonical bytes and SHA-256; durable encoded rows must meet every original cap. Never treat a codec roundtrip or one passed scientific lane as dual scientific evidence. No bounds, records, registry rows, or prior terminal claims changed by this engineering qualification.
