#!/usr/bin/env python3
"""Fabricated codec tests only: no Hamiltonian, source fixture or producer calculation."""
import base64
import copy
import json
import unittest
from fractions import Fraction

import hchain39_rational_codec as c


def maximum(spec):
    if not c.is_rational(spec):
        return spec[1]
    a, b = spec[0][1], spec[1][1]
    # Full-width powers and odd numerator, guaranteed coprime without search.
    n = a if a % 2 else a-1
    d = 1 << (b.bit_length()-1)
    return str(Fraction(n, d))


def fabricated(p, n, big):
    basis = "UNRELATED-STO-" + str(p) + "G"
    # Fabricated labels only; values intentionally unrelated to physics.
    row = {
        "id": "Molecule/UNRELATED-CODEC-WIRE", "index": 1,
        "N": n, "N_up": n//2, "N_dn": n//2, "R": "99.999999999999999999" if big else "1",
        "basis": basis, "source_git": "1"*40, "source_sha": "2"*64,
        "lower": None, "raw_lower": None, "factor": n,
        "upper_physical": str(Fraction((1<<573)-1,1<<29)) if big else "1",
        "upper_total": str(Fraction((1<<579)-1,1<<29)) if big else "1", "status": "VALID-SYNTHETIC",
    }
    rat = str(Fraction("99.999999999999999999")) if big else "1"
    identity = {"sha256": "3"*64, "git": "4"*40, "bytes": 180000}
    row["proof"] = {
        "method": "positive-primitive-Gaussian-kernel-PSD-Fourier-restriction", "grid_pow2": 64,
        "a": [rat]*p, "c": [rat]*p, "literal_primitive_tokens": [[row["R"], row["R"]] for _ in range(p)],
        "spacing": rat, "normalization": dict(c.NORMALIZATION),
        "up_sites": list(range(0, n, 2)), "dn_sites": list(range(1, n, 2)),
        "hardy": {"relative_derivative_factor":"1/2", "hardy_constant":4,
                  "pair_count":n*(n-1)//2, "gradient_identity_N":n},
        "raw_factor": n, "source_roles": {k: dict(identity) for k in
            ("SYNTH-1-main.json","SYNTH-1-pin.json","SYNTH-1-BASIS.dat")},
        "operator_omission": "all negative electron-nucleus attractions only",
        "envelope_kind": "UPPER-ENVELOPE-NOT-EXPECTATION",
    }
    proof = row["proof"]
    for key, layout in c.TABLES:
        proof[key] = []
        for expected in c.expected_indices(key, p, n):
            r = {k: maximum(spec) if big else ("1" if c.is_rational(spec) else 1)
                 for k, spec in layout}
            for i, v in enumerate(expected):
                r[layout[i][0]] = v
            proof[key].append(r)
    for path, spec in c.AGG:
        c.put(proof, path, maximum(spec) if big else ("1" if c.is_rational(spec) else 1))
    return row


def actual_role_shape(row):
    # Second fabricated case exercises all signed stationary fields and real selector syntax.
    row["status"] = "VALID-FIRST-UPPER"
    row["index"] = 38
    row["basis"] = row["basis"].removeprefix("UNRELATED-")
    row["lower"] = "-"+ "9"*134
    row["raw_lower"] = "-"+ "8"*134
    row["id"] = "R"*32
    identity = {"sha256":"3"*64,"git":"4"*40,"bytes":180000}
    row["proof"]["source_roles"] = {k: dict(identity) for k in
        ("SOURCE-38-main.json", "SOURCE-38-pin.json",
         "BASIS-sto6g.dat" if row["basis"] == "STO-6G" else "BASIS-sto3g.dat")}
    return row


def changed_payload(encoded, change):
    value = json.loads(encoded)
    codec = value["proof"]["codec"]
    bank = bytearray(base64.b64decode(codec["payload"]))
    change(bank)
    codec["payload"] = base64.b64encode(bank).decode()
    codec["payload_sha"] = c.sha(bytes(bank))
    return c.canon(value)


class CodecTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.maximum = fabricated(6, 50, True)
        cls.legacy = c.canon(cls.maximum)
        cls.wire = c.encode(cls.legacy)
        cls.q_start = c.HEADER_BYTES
        cls.q_a_num = cls.q_start+1
        cls.q_a_den = cls.q_a_num+9

    def test_layout_and_maximum(self):
        self.assertEqual(tuple(map(c.layout_size,(c.Q,c.KINETIC,c.NUCLEAR,c.AGG))),
                         (321,228,39,2716))
        self.assertEqual(c.payload_size(6,50),14777)
        obj = json.loads(self.wire)
        b64 = obj["proof"]["codec"]["payload"]
        self.assertEqual(len(b64),19704)
        self.assertEqual(c.decode(self.wire),self.legacy)
        self.assertLessEqual(len(self.wire),23800)
        realish = c.canon(actual_role_shape(copy.deepcopy(self.maximum)))
        wire2 = c.encode(realish)
        self.assertEqual(c.decode(wire2),realish)
        self.assertLessEqual(len(wire2),23800)
        self.assertEqual(c.encode(c.decode(wire2)),wire2)
        print("fabricated max shape payload bytes",14777,"base64 bytes",len(b64),
              "legacy JSON bytes",len(self.legacy),"encoded JSON bytes",len(self.wire),
              "signed stationary case legacy/encoded",len(realish),len(wire2))

    def test_small(self):
        raw = c.canon(fabricated(3,4,False))
        packed = c.encode(raw)
        self.assertEqual(c.decode(packed),raw)
        self.assertEqual(c.encode(c.decode(packed)),packed)

    def test_leading_bits(self):
        # First a numerator is nine bytes, but only 67 significant bits allowed.
        bad = changed_payload(self.wire,lambda b:b.__setitem__(self.q_a_num,128))
        with self.assertRaisesRegex(ValueError,"INTEGER_WIDTH"):
            c.decode(bad)
        row = copy.deepcopy(self.maximum)
        row["proof"]["q_terms"][0]["a"] = str(1<<67)
        with self.assertRaisesRegex(ValueError,"INTEGER_WIDTH"):
            c.encode(c.canon(row))

    def test_denominator_zero(self):
        bad = changed_payload(self.wire,lambda b:b.__setitem__(
            slice(self.q_a_den,self.q_a_den+8),b"\0"*8))
        with self.assertRaisesRegex(ValueError,"RATIONAL_CANONICAL"):
            c.decode(bad)
        row = copy.deepcopy(self.maximum)
        row["proof"]["q_terms"][0]["a"]="1/0"
        with self.assertRaisesRegex(ValueError,"RATIONAL_GRAMMAR"):
            c.encode(c.canon(row))

    def test_nonreduced_and_sign(self):
        def twice(bank):
            bank[self.q_a_num:self.q_a_num+9]=(2).to_bytes(9,"big")
            bank[self.q_a_den:self.q_a_den+8]=(2).to_bytes(8,"big")
        with self.assertRaisesRegex(ValueError,"RATIONAL_CANONICAL"):
            c.decode(changed_payload(self.wire,twice))
        for val, reason in (("2/2","RATIONAL_CANONICAL"),("01","RATIONAL_GRAMMAR"),
                            ("-1","RATIONAL_CANONICAL"),("0","RATIONAL_CANONICAL"),
                            ("1/-2","RATIONAL_GRAMMAR")):
            row = copy.deepcopy(self.maximum)
            row["proof"]["q_terms"][0]["a"]=val
            with self.assertRaisesRegex(ValueError,reason):
                c.encode(c.canon(row))

    def test_base64(self):
        for kind, reason in (("truncate","BASE64_LENGTH"),("alphabet","BASE64_FORMAT"),
                             ("unused-bits","BASE64_CANONICAL"),("extra","BASE64_LENGTH")):
            obj=json.loads(self.wire)
            codec=obj["proof"]["codec"]
            b=codec["payload"]
            if kind=="truncate": codec["payload"]=b[:-1]
            if kind=="alphabet": codec["payload"]="!"+b[1:]
            if kind=="extra": codec["payload"]=b+"AAAA"
            if kind=="unused-bits":
                # 14777 mod 3 == 2, so final sextet preceding '=' has two zero pad bits.
                alphabet="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"
                self.assertTrue(b.endswith("=") and not b.endswith("=="))
                val=alphabet.index(b[-2]);self.assertEqual(val%4,0)
                codec["payload"]=b[:-2]+alphabet[val+1]+"="
            with self.assertRaisesRegex(ValueError,reason):
                c.decode(c.canon(obj))

    def test_header_counts_version(self):
        for index,value in ((0,0),(8,3),(9,48),(10,5),(11,35),(12,48),
                            (13,0),(15,1)):
            bad=changed_payload(self.wire,lambda b:b.__setitem__(index,value))
            with self.assertRaisesRegex(ValueError,"HEADER"):
                c.decode(bad)
        obj=json.loads(self.wire);obj["proof"]["codec"]["version"]="wrong"
        with self.assertRaisesRegex(ValueError,"VERSION"):c.decode(c.canon(obj))

    def test_order(self):
        row=copy.deepcopy(self.maximum)
        arr=row["proof"]["kinetic_terms"]
        arr[0],arr[1]=arr[1],arr[0]
        with self.assertRaisesRegex(ValueError,"ORDER"):c.encode(c.canon(row))
        def swap(bank):
            start=c.HEADER_BYTES; w=c.layout_size(c.Q)
            r,s=bank[start:start+w],bank[start+w:start+2*w]
            bank[start:start+w]=s;bank[start+w:start+2*w]=r
        with self.assertRaisesRegex(ValueError,"ORDER"):c.decode(changed_payload(self.wire,swap))

    def test_schema_and_counts(self):
        for change,reason in (
            (lambda x:x["proof"].update(unexpected="x"),"SCHEMA"),
            (lambda x:x["proof"].pop("q_0"),"SCHEMA"),
            (lambda x:x["proof"]["q_terms"][0].update(extra=1),"SCHEMA"),
            (lambda x:x["proof"]["q_terms"].pop(),"COUNT"),
            (lambda x:x["proof"]["kinetic_terms"].pop(),"COUNT"),
            (lambda x:x["proof"]["nuclear_terms"].pop(),"COUNT"),
            (lambda x:x["proof"]["source_roles"].pop("SYNTH-1-pin.json"),"SCHEMA"),
            (lambda x:x.update(N=True),"COUNT"),
        ):
            row=copy.deepcopy(self.maximum);change(row)
            with self.assertRaisesRegex(ValueError,reason):c.encode(c.canon(row))
        row=json.loads(self.wire);row["proof"]["codec"]["extra"]=True
        with self.assertRaisesRegex(ValueError,"SCHEMA"):c.decode(c.canon(row))

    def test_hashes(self):
        for key,reason in (("payload_sha","PAYLOAD_HASH"),("legacy_sha","LEGACY_HASH")):
            obj=json.loads(self.wire);obj["proof"]["codec"][key]="0"*64
            with self.assertRaisesRegex(ValueError,reason):c.decode(c.canon(obj))
        obj=json.loads(self.wire);obj["proof"]["codec"]["legacy_bytes"]+=1
        with self.assertRaisesRegex(ValueError,"LEGACY_HASH"):c.decode(c.canon(obj))

    def test_json_and_caps(self):
        with self.assertRaisesRegex(ValueError,"JSON_DUPLICATE"):
            c.decode(b'{"id":"a","id":"b"}\n')
        with self.assertRaisesRegex(ValueError,"JSON_CANONICAL"):
            c.decode(self.wire+b" ")
        with self.assertRaisesRegex(ValueError,"RAW_CAP"):
            c.decode(b" "*23801)
        with self.assertRaisesRegex(ValueError,"RAW_CAP"):
            c.encode(b" "*131073)
        obj=json.loads(self.wire);obj["proof"]["codec"]["legacy_bytes"]=131073
        with self.assertRaisesRegex(ValueError,"LEGACY_CAP"):
            c.decode(c.canon(obj))


if __name__ == "__main__":
    unittest.main()
