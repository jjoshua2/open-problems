# Structural proof preflight

Before spending an irreversible one-shot proof clock, run this stdlib-only check on the exact frozen producer source and every literal JSON source twin. It parses Python as an AST; it never imports or invokes a producer, computes a target observable, or edits an input. Duplicate direct module-level function, async function and class names report both definition lines. It does not detect dynamic rebinding, imports/assignments, conditional definitions, or mathematical/semantic errors.

```sh
python3 library/test_proof_preflight.py
python3 library/proof_preflight.py \
  --checker path/to/lane-a.py --checker path/to/lane-b.py \
  --schema path/to/source-schema.json --source-root path/to/common-source
```

The schema is hand-transcribed from the **actual source predicate**, independently checked against the literal inputs and checker, not inferred from those inputs. A shared schema is fine only when all roles really accept the same shape; if lanes differ, validate each lane's schema separately. Here is a synthetic example:

```json
{
  "version": 1,
  "roles": [
    {
      "role": "example-0",
      "main": "SOURCE-0-main.json",
      "pin": "SOURCE-0-pin.json",
      "schema": {
        "type": "object",
        "required": {
          "instance_id": "string",
          "params": {
            "type": "object",
            "required": {"N": "integer", "R": "number"},
            "optional": {}
          }
        },
        "optional": {"documentary_note": "string"}
      }
    }
  ]
}
```

Required keys must exist; every other key is rejected unless explicitly declared optional and genuinely accepted by the producer. Declare separate role-specific schemas for differing official metadata. Type names: object, array, string, integer, decimal (JSON noninteger lexical number), number (integer or decimal), boolean and null. Boolean is not integer. A list of type names is a union (e.g. ["string","null"]); unstructured object/array means intentionally type-only and does not assert nested shape. Structured objects declare both required and optional maps, structured arrays declare an items schema. Strict JSON rejects repeated keys and NaN/Infinity. Main and pin must be distinct physical files (resolved path and inode identity checked before reads), byte-identical, and both conform. A decimal exponent outside the parser's supported representation is an input failure, not a traceback. Filenames are relative to the schema directory unless --source-root is given; no parent traversal or paths resolving outside that root. Each file is bounded at 8 MiB; larger literal sources need a separately reviewed metadata method.

Exit 0 means these structural checks passed, exit 1 means a structural/input failure, argparse usage errors exit 2. The check is an early engineering screen only. Preserve exact source/schema and output with the normal evidence. It does not authorize a run, verify Git/source hashes, validate scientific formulas, substitute for independent review, or revive an old terminal attempt. It should be run after source freeze and before the existing one-shot authority/clock, with no checker invocation. If an unnoticed literal schema or duplicate binding fails, fix the source in the pre-authority review, then re-freeze and independently review the changed bytes.
