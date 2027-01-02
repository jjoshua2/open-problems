#!/usr/bin/env python3
"""Read-only structural preflight for frozen proof checkers and literal source twins.

No checker imports, execution, scientific arithmetic or automatic schema inference.
"""
import argparse
import ast
import json
from decimal import Decimal, DecimalException
from pathlib import Path
import sys

MAX_BYTES = 8 << 20
TYPES = {
    "object": (dict,), "array": (list,), "string": (str,),
    "integer": (int,), "decimal": (Decimal,), "number": (int, Decimal),
    "boolean": (bool,), "null": (type(None),),
}


def read_bytes(path):
    if not path.is_file():
        raise ValueError(f"not a regular file: {path}")
    with path.open("rb") as stream:
        data = stream.read(MAX_BYTES + 1)
    if len(data) > MAX_BYTES:
        raise ValueError(f"file exceeds {MAX_BYTES} bytes: {path}")
    return data


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key {key!r}")
        result[key] = value
    return result


def reject_constant(value):
    raise ValueError(f"non-JSON constant {value}")


def decode_json(data):
    try:
        return json.loads(data.decode("utf-8"), object_pairs_hook=unique_object,
                          parse_float=Decimal, parse_constant=reject_constant)
    except DecimalException as exc:
        raise ValueError("JSON decimal exceeds supported representation") from exc


def duplicate_definitions(source, label):
    """Direct module-body names only; nested definitions/assignments are out of scope."""
    names = {}
    errors = []
    for node in ast.parse(source, filename=label).body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            if node.name in names:
                errors.append(f"{label}:{node.lineno}: duplicate module definition "
                              f"{node.name!r}; first at line {names[node.name]}")
            else:
                names[node.name] = node.lineno
    return errors


def validate_schema(schema, where="$"):
    """Reject misspelled or nondeclared schema constructs before reading sources."""
    if isinstance(schema, str):
        if schema not in TYPES:
            raise ValueError(f"{where}: unknown type {schema!r}")
        return
    if type(schema) is list:
        if not schema or any(type(x) is not str or x not in TYPES for x in schema):
            raise ValueError(f"{where}: expected a nonempty list of type names")
        if len(set(schema)) != len(schema):
            raise ValueError(f"{where}: repeated union type")
        return
    if type(schema) is not dict:
        raise ValueError(f"{where}: invalid schema")
    kind = schema.get("type")
    if kind == "object":
        if set(schema) != {"type", "required", "optional"}:
            raise ValueError(f"{where}: object needs exactly type, required, optional")
        required, optional = schema["required"], schema["optional"]
        if type(required) is not dict or type(optional) is not dict:
            raise ValueError(f"{where}: required and optional must be objects")
        if required.keys() & optional.keys():
            raise ValueError(f"{where}: repeated required/optional field")
        for key, child in {**required, **optional}.items():
            validate_schema(child, f"{where}.{key}")
    elif kind == "array":
        if set(schema) != {"type", "items"}:
            raise ValueError(f"{where}: array needs exactly type, items")
        validate_schema(schema["items"], where + "[]")
    else:
        raise ValueError(f"{where}: unknown structured type")


def check_value(value, schema, where="$"):
    """Check only literal JSON key sets and types, including nested declarations."""
    if type(schema) in (str, list):
        kinds = [schema] if type(schema) is str else schema
        if not any(type(value) in TYPES[kind] for kind in kinds):
            return [f"{where}: expected {' or '.join(kinds)}, got {type(value).__name__}"]
        return []
    kind = schema["type"]
    if type(value) not in TYPES[kind]:
        return [f"{where}: expected {kind}, got {type(value).__name__}"]
    if kind == "array":
        return [message for i, item in enumerate(value)
                for message in check_value(item, schema["items"], f"{where}[{i}]")]
    required, optional = schema["required"], schema["optional"]
    missing = sorted(required.keys() - value.keys())
    unexpected = sorted(value.keys() - required.keys() - optional.keys())
    errors = []
    if missing:
        errors.append(f"{where}: missing required keys {missing}")
    if unexpected:
        errors.append(f"{where}: undeclared keys {unexpected}")
    for key, child in {**required, **optional}.items():
        if key in value:
            errors.extend(check_value(value[key], child, f"{where}.{key}"))
    return errors


def check_twins(main, pin, schema, label):
    errors = []
    if main != pin:
        errors.append(f"{label}: source twins differ byte-for-byte")
    for role, raw in (("main", main), ("pin", pin)):
        try:
            value = decode_json(raw)
            errors.extend(check_value(value, schema, f"{label}/{role}"))
        except (ValueError, UnicodeError, RecursionError) as exc:
            errors.append(f"{label}/{role}: invalid JSON: {exc}")
    return errors


def validate_manifest(manifest):
    if (type(manifest) is not dict or set(manifest) != {"version", "roles"}
            or type(manifest["version"]) is not int or manifest["version"] != 1
            or type(manifest["roles"]) is not list or not manifest["roles"]):
        raise ValueError("manifest needs version 1 and a nonempty roles array")
    seen = set()
    for entry in manifest["roles"]:
        if type(entry) is not dict or set(entry) != {"role", "main", "pin", "schema"}:
            raise ValueError("role needs exactly role, main, pin, schema")
        role, main, pin = (entry[k] for k in ("role", "main", "pin"))
        if any(type(x) is not str or not x for x in (role, main, pin)):
            raise ValueError("role and twin filenames must be nonempty strings")
        if role in seen or main == pin:
            raise ValueError(f"{role}: repeated role or same twin filename")
        seen.add(role)
        validate_schema(entry["schema"], role)


def source_path(root, name):
    relative = Path(name)
    if relative.is_absolute() or ".." in relative.parts:
        raise ValueError(f"expected relative source path without parent traversal: {name!r}")
    path = (root / relative).resolve(strict=True)
    if not path.is_relative_to(root):
        raise ValueError(f"source path escapes root: {name!r}")
    return path


def twin_paths(root, main, pin):
    a, b = source_path(root, main), source_path(root, pin)
    if a == b or a.samefile(b):
        raise ValueError("source twins resolve to the same physical file")
    return a, b


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checker", action="append", default=[], type=Path,
                        help="Python checker source; repeat for independent lane sources")
    parser.add_argument("--schema", type=Path, help="explicit version 1 twin-schema manifest")
    parser.add_argument("--source-root", type=Path,
                        help="directory containing relative source twins (default: schema directory)")
    args = parser.parse_args(argv)
    if not args.checker and not args.schema:
        parser.error("provide at least one --checker or --schema")
    if args.source_root and not args.schema:
        parser.error("--source-root requires --schema")
    errors = []
    for checker in args.checker:
        try:
            errors.extend(duplicate_definitions(read_bytes(checker), str(checker)))
        except (OSError, ValueError, SyntaxError, RecursionError) as exc:
            errors.append(f"{checker}: cannot inspect source: {exc}")
    if args.schema:
        try:
            manifest = decode_json(read_bytes(args.schema))
            validate_manifest(manifest)
            root = (args.source_root or args.schema.parent).resolve(strict=True)
            if not root.is_dir():
                raise ValueError("source root must be a directory")
            for entry in manifest["roles"]:
                try:
                    a, b = twin_paths(root, entry["main"], entry["pin"])
                    main_bytes = read_bytes(a)
                    pin_bytes = read_bytes(b)
                    errors.extend(check_twins(main_bytes, pin_bytes, entry["schema"],
                                              entry["role"]))
                except (OSError, ValueError, RecursionError) as exc:
                    errors.append(f"{entry['role']}: {exc}")
        except (OSError, ValueError, RecursionError) as exc:
            errors.append(f"schema manifest: {exc}")
    if errors:
        print("PREFLIGHT FAIL", file=sys.stderr)
        for error in errors:
            print(error, file=sys.stderr)
        return 1
    print("PREFLIGHT PASS (structural checks only; not scientific validation)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
