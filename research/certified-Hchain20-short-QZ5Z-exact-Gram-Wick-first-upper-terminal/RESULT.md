# Hchain20 short QZ/5Z fixed Gram/Wick first upper — terminal capacity nonadmission

**Outcome: no target was admitted or computed, no bound/registry entry changed.** Claim 589b6d08ac627e763fe94ac97ad8f4299fe0727d is closed. All target and generic source scopes remain frozen; this is a measured capacity failure, not a mathematical disproof.

- Lane A: both independent complete unrelated N32 pilot proofs and all 48 controls passed. Actual conservative forecast 225.343483440 s < 240 s; evidence projection 13,802,865 B < 14 MiB.
- Lane B: both complete unrelated pilot proofs and all 48 controls (68 typed subchecks) independently passed; all resources and raw custody checked. The actual conservative forecast was 247.874330600 s, **7.874330600 s over the locked 240-s target cap**. Projection 14,353,852 B < 14 MiB. B exited native 1 on generic capacity, so both target authorities stayed absent. No reroll or deadline extension.
- An earlier preclock setup NONWIN occurred because the already staged directory was present. The exact untouched inputs and failure were sealed and independently reviewed; the unchanged setup subsequently passed before any authorization or scientific calculation. Included in the forensic archive and not counted as a scientific rerun.

The independently verified generic normalized Gram-inverse and complete signed grouped Wick method itself remains sound on these unrelated fixtures. A distinct future capacity improvement could be considered with a new prospective design, not by altering this locked run.

[A independent review](A-REVIEW.md) · [B independent terminal review](B-REVIEW.md) · [Preclock incident](PRECLOCK-REVIEW.md) · [A actual summary](A-GENERIC.json) · [B actual summary](B-GENERIC.json)

## Complete reproducible evidence

59 binary chunks in `evidence/`, each independently Git-hashed at upload. Verify `PARTS.sha256` from within the evidence directory; then concatenate in lexical order:
```sh
cd evidence
sha256sum -c ../PARTS.sha256
cat evidence.tar.gz.part-* > /tmp/Hchain20-terminal-evidence.tar.gz
echo "bb3ce471e3cba5880459a79d006ecc6e8be33cee33f74739ee84e8514f3ba892  /tmp/Hchain20-terminal-evidence.tar.gz" | sha256sum -c -
```
The archive contains both all-source stages and raw checker outputs, independent read-only audits, native inner/outer monitor logs and receipts, original clock, immutable source and parent activation, and preclock forensic preservation. Audit scripts refer to the original /tmp paths; unpack into an isolated environment preserving names. Do not rerun the actual checker or bypass the locked admission.
