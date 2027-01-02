#!/usr/bin/env python3
"""Hchain39 fixed-rational-1 lossless structural codec. No physics or checker imports."""
import base64
import binascii
import hashlib
import json
import math
import re
from fractions import Fraction

VERSION = "B-FIXED-RATIONAL-1"
MAGIC = b"H39RAT1\0"
ROW_CAP = 32768
WIRE_CAP = 23800
SKELETON_CAP = 4096
LEGACY_CAP = 131072
HEADER_BYTES = 16

# Scalar specs are (width bytes, inclusive integer maximum).
# Rational specs contain exact positive reduced numerator/denominator scalar specs.
def bits(width, n):
    return (width, (1 << n) - 1)


def rat(nw, nb, dw, db):
    return (bits(nw, nb), bits(dw, db))


Q = (
    ("i", (1, 5)), ("a", rat(9, 67, 8, 60)), ("c", rat(9, 67, 8, 60)),
    ("exp_majorant", rat(24, 189, 27, 209)), ("m", (2, 256)),
    ("pow2_lower", ((1, 1), (33, 1 << 256))),
    ("sqrt_arg", rat(8, 63, 9, 67)), ("sqrt_floor_tick", bits(12, 96)),
    ("f", rat(20, 156, 49, 388)), ("weighted", rat(37, 290, 64, 508)),
)
KINETIC = (
    ("i", (1, 5)), ("j", (1, 5)), ("overlap4", rat(51, 408, 51, 408)),
    ("root4_ceil_tick", (9, 1 << 64)), ("mu", rat(17, 136, 16, 128)),
    ("weighted", rat(42, 335, 40, 313)),
)
NUCLEAR = (
    ("separation", (1, 49)), ("count", (1, 49)),
    ("distance", rat(10, 73, 8, 60)), ("term", rat(9, 66, 10, 73)),
)
AGG = (
    ("q_0", rat(78, 617, 64, 508)), ("tau", rat(213, 1699, 210, 1673)),
    ("K_hi", rat(277, 2213, 287, 2290)),
    ("hardy.sqrt_arg", rat(278, 2219, 287, 2290)),
    ("hardy.sqrt_ceil_tick", bits(43, 338)),
    ("hardy.per_atom_ee_upper", (bits(43, 338), (9, 1 << 64))),
    ("V_nn", rat(55, 433, 46, 361)), ("pre_ceiling", rat(409, 3270, 341, 2728)),
    ("physical_tick", (bits(72, 573), (4, 10**9))),
)
TABLES = (("q_terms", Q), ("kinetic_terms", KINETIC), ("nuclear_terms", NUCLEAR))
TOP = frozenset("id index N N_up N_dn R basis source_git source_sha lower raw_lower factor upper_physical upper_total status proof".split())
STATIONARY = frozenset("method grid_pow2 a c literal_primitive_tokens spacing normalization up_sites dn_sites hardy raw_factor source_roles operator_omission envelope_kind".split())
PACKED = frozenset(("q_terms", "kinetic_terms", "nuclear_terms", "q_0", "tau", "K_hi", "V_nn", "pre_ceiling", "physical_tick"))
HARDY = frozenset(("relative_derivative_factor", "hardy_constant", "pair_count", "gradient_identity_N"))
HARDY_PACKED = frozenset(("sqrt_arg", "sqrt_ceil_tick", "per_atom_ee_upper"))
CODEC = frozenset(("version", "payload", "payload_sha", "legacy_sha", "legacy_bytes"))
NORMALIZATION = {
    "gaussian_marginal_variance_factor": 1, "fourier_period_numerator": 2,
    "pi_lower": 3, "pi_upper": "22/7", "ln2_lower": "1/2",
    "cross_primitive_kernel": "PSD-GAUSSIAN-POSITIVE-AMPLITUDE",
}
RATIONAL_RE = re.compile(r"-?(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?\Z")
DECIMAL_RE = re.compile(r"[0-9]+(?:\.[0-9]+)?\Z")


def need(condition, reason):
    if not condition:
        raise ValueError(reason)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def canon(value):
    return (json.dumps(value, sort_keys=True, separators=(",", ":"),
                       ensure_ascii=True, allow_nan=False) + "\n").encode("ascii")


def unique(pairs):
    obj = {}
    for key, value in pairs:
        need(key not in obj, "JSON_DUPLICATE")
        obj[key] = value
    return obj


def reject_number(_):
    raise ValueError("JSON_NUMBER")


def parse(raw, limit):
    need(type(raw) is bytes and 0 < len(raw) <= limit, "RAW_CAP")
    try:
        value = json.loads(raw.decode("ascii"), object_pairs_hook=unique,
                           parse_float=reject_number, parse_constant=reject_number)
        need(canon(value) == raw, "JSON_CANONICAL")
    except (UnicodeError, RecursionError) as exc:
        raise ValueError("JSON_FORMAT") from exc
    return value


def fields(value, expected):
    need(type(value) is dict and value.keys() == expected, "SCHEMA")


def text(value, limit, pattern=None):
    need(type(value) is str and 0 < len(value) <= limit and value.isascii(),
         "SCHEMA")
    if pattern is not None:
        need(re.fullmatch(pattern, value) is not None, "SCHEMA")


def hexsha(value, length):
    text(value, length, "[0-9a-f]{" + str(length) + "}")


def rational(value, limit, positive):
    need(type(value) is str and 0 < len(value) <= limit and value.isascii()
         and RATIONAL_RE.fullmatch(value), "RATIONAL_GRAMMAR")
    f = Fraction(value)
    need(str(f) == value and (not positive or f > 0), "RATIONAL_CANONICAL")
    return f


def uint(value, spec):
    width, maximum = spec
    need(type(value) is int and 0 <= value <= maximum, "INTEGER_WIDTH")
    return value.to_bytes(width, "big")


def is_rational(spec):
    return isinstance(spec[0], tuple)


def size(spec):
    return sum(s[0] for s in spec) if is_rational(spec) else spec[0]


def layout_size(layout):
    return sum(size(spec) for _, spec in layout)


def payload_size(p, n):
    need(type(p) is int and p in (3, 6) and type(n) is int and 4 <= n <= 50
         and n % 2 == 0, "COUNT")
    return HEADER_BYTES + p*layout_size(Q) + p*p*layout_size(KINETIC) + (
        n-1)*layout_size(NUCLEAR) + layout_size(AGG)


def header(p, n):
    return MAGIC + bytes((p, n, p, p*p, n-1)) + payload_size(p, n).to_bytes(2, "big") + b"\0"


def pack(value, spec):
    if not is_rational(spec):
        return uint(value, spec)
    # Each decimal digit count is safely bounded by three times each byte width.
    f = rational(value, 3*size(spec)+1, True)
    return uint(f.numerator, spec[0]) + uint(f.denominator, spec[1])


class Reader:
    def __init__(self, data, p, n):
        expected = header(p, n)
        need(len(data) == payload_size(p, n) and data[:HEADER_BYTES] == expected,
             "HEADER")
        self.data = data
        self.pos = HEADER_BYTES

    def read_uint(self, spec):
        width, maximum = spec
        end = self.pos + width
        need(end <= len(self.data), "TRUNCATED")
        value = int.from_bytes(self.data[self.pos:end], "big")
        self.pos = end
        need(value <= maximum, "INTEGER_WIDTH")
        return value

    def read(self, spec):
        if not is_rational(spec):
            return self.read_uint(spec)
        a, b = self.read_uint(spec[0]), self.read_uint(spec[1])
        need(a > 0 and b > 0 and math.gcd(a, b) == 1, "RATIONAL_CANONICAL")
        return str(Fraction(a, b))


def typed_constants(actual, expected):
    fields(actual, expected.keys())
    need(all(type(actual[k]) is type(v) and actual[k] == v for k, v in expected.items()),
         "SCHEMA")


def shape(row, encoded):
    fields(row, TOP)
    index, n = row["index"], row["N"]
    synthetic = row["status"] == "VALID-SYNTHETIC"
    need(row["status"] in ("VALID-SYNTHETIC", "VALID-FIRST-UPPER"), "SCHEMA")
    need(type(index) is int and 0 <= index < (2 if synthetic else 39), "COUNT")
    need(type(n) is int and 4 <= n <= 50 and n % 2 == 0, "COUNT")
    need(type(row["N_up"]) is type(row["N_dn"]) is type(row["factor"]) is int
         and row["N_up"] == row["N_dn"] == n//2 and row["factor"] == n, "COUNT")
    basis = row["basis"]
    prefix = "UNRELATED-" if synthetic else ""
    need(basis in (prefix+"STO-3G", prefix+"STO-6G"), "SCHEMA")
    p = 3 if basis == prefix+"STO-3G" else 6
    text(row["id"], 32, r"[A-Za-z0-9_./+-]+")
    text(row["R"], 21, DECIMAL_RE)
    hexsha(row["source_git"], 40)
    hexsha(row["source_sha"], 64)
    if synthetic:
        need(row["lower"] is None and row["raw_lower"] is None, "SCHEMA")
    else:
        rational(row["lower"], 135, False)
        rational(row["raw_lower"], 135, False)
    rational(row["upper_physical"], 185, True)
    rational(row["upper_total"], 187, True)
    proof = row["proof"]
    fields(proof, STATIONARY | ({"codec"} if encoded else PACKED))
    need(proof["method"] == "positive-primitive-Gaussian-kernel-PSD-Fourier-restriction"
         and type(proof["grid_pow2"]) is int and proof["grid_pow2"] == 64, "SCHEMA")
    for key in ("a", "c"):
        need(type(proof[key]) is list and len(proof[key]) == p, "COUNT")
        for x in proof[key]:
            rational(x, 42, True)
    need(type(proof["literal_primitive_tokens"]) is list
         and len(proof["literal_primitive_tokens"]) == p, "COUNT")
    for pair in proof["literal_primitive_tokens"]:
        need(type(pair) is list and len(pair) == 2, "COUNT")
        for token in pair:
            text(token, 21, DECIMAL_RE)
    rational(proof["spacing"], 42, True)
    typed_constants(proof["normalization"], NORMALIZATION)
    for key, start in (("up_sites", 0), ("dn_sites", 1)):
        sites = proof[key]
        need(type(sites) is list and all(type(i) is int for i in sites)
             and sites == list(range(start, n, 2)), "COUNT")
    hardy = proof["hardy"]
    fields(hardy, HARDY if encoded else HARDY | HARDY_PACKED)
    typed_constants({k: hardy[k] for k in HARDY}, {
        "relative_derivative_factor": "1/2", "hardy_constant": 4,
        "pair_count": n*(n-1)//2, "gradient_identity_N": n,
    })
    need(type(proof["raw_factor"]) is int and proof["raw_factor"] == n
         and proof["operator_omission"] == "all negative electron-nucleus attractions only"
         and proof["envelope_kind"] == "UPPER-ENVELOPE-NOT-EXPECTATION", "SCHEMA")
    roles = proof["source_roles"]
    stem = ("SYNTH-" if synthetic else "SOURCE-") + str(index)
    third = stem+"-BASIS.dat" if synthetic else ("BASIS-sto3g.dat" if p == 3 else "BASIS-sto6g.dat")
    fields(roles, {stem+"-main.json", stem+"-pin.json", third})
    for role, identity in roles.items():
        text(role, 32, r"[A-Za-z0-9][A-Za-z0-9._-]*")
        fields(identity, {"sha256", "git", "bytes"})
        hexsha(identity["sha256"], 64)
        hexsha(identity["git"], 40)
        need(type(identity["bytes"]) is int and 0 < identity["bytes"] <= 180000, "SCHEMA")
    return p, n


def expected_indices(key, p, n):
    if key == "q_terms":
        return [(i,) for i in range(p)]
    if key == "kinetic_terms":
        return [(i, j) for i in range(p) for j in range(p)]
    return [(j, n-j) for j in range(1, n)]


def get(proof, path):
    parts = path.split(".")
    return proof[parts[0]][parts[1]] if len(parts) == 2 else proof[path]


def put(proof, path, value):
    parts = path.split(".")
    if len(parts) == 2:
        proof[parts[0]][parts[1]] = value
    else:
        proof[path] = value


def delete(proof, path):
    parts = path.split(".")
    if len(parts) == 2:
        del proof[parts[0]][parts[1]]
    else:
        del proof[path]


def pack_bank(proof, p, n):
    output = bytearray(header(p, n))
    for key, layout in TABLES:
        records = proof[key]
        indices = expected_indices(key, p, n)
        need(type(records) is list and len(records) == len(indices), "COUNT")
        for row, expected in zip(records, indices, strict=True):
            fields(row, {k for k, _ in layout})
            need(tuple(row[k] for k, _ in layout[:len(expected)]) == expected,
                 "ORDER")
            for field, spec in layout:
                output.extend(pack(row[field], spec))
        del proof[key]
    for path, spec in AGG:
        output.extend(pack(get(proof, path), spec))
        delete(proof, path)
    need(len(output) == payload_size(p, n), "PAYLOAD_SIZE")
    return bytes(output)


def unpack_bank(proof, data, p, n):
    reader = Reader(data, p, n)
    for key, layout in TABLES:
        records = []
        for expected in expected_indices(key, p, n):
            row = {k: reader.read(spec) for k, spec in layout}
            need(tuple(row[k] for k, _ in layout[:len(expected)]) == expected,
                 "ORDER")
            records.append(row)
        proof[key] = records
    for path, spec in AGG:
        put(proof, path, reader.read(spec))
    need(reader.pos == len(reader.data), "TRAILER")


def encode(legacy):
    row = parse(legacy, LEGACY_CAP)
    p, n = shape(row, False)
    proof = row["proof"]
    payload = pack_bank(proof, p, n)
    proof["codec"] = {"version": VERSION, "payload": "", "payload_sha": sha(payload),
                      "legacy_sha": sha(legacy), "legacy_bytes": len(legacy)}
    need(len(canon(row)) <= SKELETON_CAP, "SKELETON_CAP")
    proof["codec"]["payload"] = base64.b64encode(payload).decode("ascii")
    encoded = canon(row)
    need(len(encoded) <= WIRE_CAP <= ROW_CAP, "WIRE_CAP")
    # Public encode requires byte-for-byte legacy closure through the bounded decoder.
    need(decode(encoded) == legacy, "ROUNDTRIP")
    return encoded


def decode(encoded):
    row = parse(encoded, WIRE_CAP)
    p, n = shape(row, True)
    proof = row["proof"]
    codec = proof["codec"]
    fields(codec, CODEC)
    need(codec["version"] == VERSION, "VERSION")
    for key in ("payload_sha", "legacy_sha"):
        hexsha(codec[key], 64)
    need(type(codec["legacy_bytes"]) is int
         and 0 < codec["legacy_bytes"] <= LEGACY_CAP, "LEGACY_CAP")
    b64 = codec["payload"]
    expected = payload_size(p, n)
    need(type(b64) is str and b64.isascii() and len(b64) == 4*((expected+2)//3),
         "BASE64_LENGTH")
    codec["payload"] = ""
    need(len(canon(row)) <= SKELETON_CAP, "SKELETON_CAP")
    try:
        payload = base64.b64decode(b64, validate=True)
    except (binascii.Error, ValueError) as exc:
        raise ValueError("BASE64_FORMAT") from exc
    need(base64.b64encode(payload).decode("ascii") == b64, "BASE64_CANONICAL")
    need(len(payload) == expected and sha(payload) == codec["payload_sha"],
         "PAYLOAD_HASH")
    del proof["codec"]
    unpack_bank(proof, payload, p, n)
    shape(row, False)
    legacy = canon(row)
    need(len(legacy) <= LEGACY_CAP and len(legacy) == codec["legacy_bytes"]
         and sha(legacy) == codec["legacy_sha"], "LEGACY_HASH")
    return legacy
