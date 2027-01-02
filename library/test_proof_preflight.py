#!/usr/bin/env python3
"""Synthetic tests of the structural-only preflight; no producer execution."""
import contextlib
import io
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import proof_preflight as pf


SCHEMA = {
    "type": "object",
    "required": {
        "id": "string", "count": "integer",
        "params": {"type": "object", "required": {"r": "number"}, "optional": {}},
    },
    "optional": {"coverage": {"type": "array", "items": "string"}},
}


class PreflightTests(unittest.TestCase):
    def test_direct_defs(self):
        source = b"def q(): pass\nclass C: pass\nasync def q(): pass\nclass C: pass\n"
        self.assertEqual(pf.duplicate_definitions(source, "checker.py"), [
            "checker.py:3: duplicate module definition 'q'; first at line 1",
            "checker.py:4: duplicate module definition 'C'; first at line 2",
        ])

    def test_does_not_execute_or_confuse_nested(self):
        source = b"raise RuntimeError('never run')\ndef a():\n def inner(): pass\ndef b():\n def inner(): pass\n"
        self.assertEqual(pf.duplicate_definitions(source, "checker.py"), [])

    def test_syntax(self):
        with self.assertRaises(SyntaxError):
            pf.duplicate_definitions(b"def broken(:", "checker.py")

    def test_schema_and_optional(self):
        pf.validate_schema(SCHEMA)
        for raw in (b'{"id":"a","count":2,"params":{"r":1}}',
                    b'{"id":"a","count":2,"params":{"r":2.4},"coverage":["x"]}'):
            self.assertEqual(pf.check_twins(raw, raw, SCHEMA, "source"), [])
        strict = {**SCHEMA, "optional": {}}
        self.assertEqual(pf.check_twins(raw, raw, strict, "source"), [
            "source/main: undeclared keys ['coverage']",
            "source/pin: undeclared keys ['coverage']",
        ])

    def test_wrong_types_and_nested_keys(self):
        raw = b'{"id":"a","count":true,"params":{"r":"2","extra":0},"coverage":[false]}'
        errors = pf.check_twins(raw, raw, SCHEMA, "source")
        self.assertEqual(len(errors), 8)
        self.assertIn("source/main.count: expected integer, got bool", errors)
        self.assertIn("source/main.params: undeclared keys ['extra']", errors)
        self.assertIn("source/main.params.r: expected number, got str", errors)
        self.assertIn("source/main.coverage[0]: expected string, got bool", errors)

    def test_exact_twins_and_missing(self):
        a = b'{"id":"a","count":2,"params":{"r":1}}'
        b = a + b"\n"
        self.assertEqual(pf.check_twins(a, b, SCHEMA, "source"),
                         ["source: source twins differ byte-for-byte"])
        errors = pf.check_twins(a, b"{}", SCHEMA, "source")
        self.assertIn("source/pin: missing required keys ['count', 'id', 'params']", errors)

    def test_strict_json(self):
        for raw in (b'{"x":1,"x":2}', b'{"x":NaN}', b'{"x":Infinity}', b'\xff'):
            with self.assertRaises(ValueError):
                pf.decode_json(raw)

    def test_decimal_overflow(self):
        raw = b'{"x":1e999999999999999999999999999999999999999}'
        with self.assertRaisesRegex(ValueError, 'decimal exceeds supported representation'):
            pf.decode_json(raw)
        errors = pf.check_twins(raw, raw, 'object', 'source')
        self.assertEqual(len(errors), 2)
        self.assertTrue(all('invalid JSON: JSON decimal exceeds supported representation' in e
                            for e in errors))

    def test_same_physical_twins(self):
        path = Path(sys.executable).resolve(strict=True)
        with self.assertRaisesRegex(ValueError, 'same physical file'):
            pf.twin_paths(path.parent, path.name, './' + path.name)
        # A distinct path with same inode (hardlink); mocked only to avoid filesystem writes.
        other = path.with_name('different-name')
        with patch.object(pf, 'source_path', side_effect=[path, other]), \
                patch.object(Path, 'samefile', return_value=True) as same:
            with self.assertRaisesRegex(ValueError, 'same physical file'):
                pf.twin_paths(path.parent, 'main', 'pin')
            same.assert_called_once_with(other)
        # Use an existing interpreter symlink where available (no file creation).
        aliases = [p for p in path.parent.glob("python*")
                   if p.is_symlink() and p.resolve() == path]
        if aliases:
            with self.assertRaisesRegex(ValueError, "same physical file"):
                pf.twin_paths(path.parent, path.name, aliases[0].name)
        # Also guarantee a portable mocked resolved-symlink case.
        with patch.object(pf, 'source_path', side_effect=[path, path]):
            with self.assertRaisesRegex(ValueError, 'same physical file'):
                pf.twin_paths(path.parent, 'main', 'symlink')

    def test_invalid_schema(self):
        for schema in ("integar", ["integer", "bogus"], ["number","number"],
                       {"type":"object","required":{}},
                       {"type":"object","required":{"k":"string"},"optional":{"k":"null"}}):
            with self.assertRaises(ValueError):
                pf.validate_schema(schema)

    def test_manifest_roles(self):
        entry = {"role":"row0","main":"main.json","pin":"pin.json","schema":SCHEMA}
        pf.validate_manifest({"version":1,"roles":[entry]})
        for bad in ({"version":True,"roles":[entry]},
                    {"version":1,"roles":[entry,entry]},
                    {"version":1,"roles":[{**entry,"pin":"main.json"}]}):
            with self.assertRaises(ValueError):
                pf.validate_manifest(bad)

    def test_no_parent_traversal(self):
        for name in ("/etc/passwd", "../row.json"):
            with self.assertRaises(ValueError):
                pf.source_path(Path.cwd(), name)

    def test_cli_exit(self):
        with patch.object(pf, "read_bytes", return_value=b"def q(): pass\ndef q(): pass\n"), \
                contextlib.redirect_stderr(io.StringIO()) as err:
            self.assertEqual(pf.main(["--checker", "ignored.py"]), 1)
            self.assertIn("first at line 1", err.getvalue())
        with patch.object(pf, "read_bytes", return_value=b"raise RuntimeError('never run')"), \
                contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(pf.main(["--checker", "ignored.py"]), 0)
            self.assertIn("structural checks only", out.getvalue())


if __name__ == "__main__":
    unittest.main()
