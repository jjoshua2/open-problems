# SPDX-License-Identifier: Apache-2.0
"""Offline checks of all frozen follow-up states and reported estimates. Needs NumPy and SciPy."""
from pathlib import Path
import hashlib
import json
import subprocess
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent


def read(name, sha):
    path = ROOT/name
    if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
        raise ValueError(f"Digest mismatch for {name}")
    with np.load(path, allow_pickle=False) as z:
        result = dict(z)
    for value in result.values():
        if not np.isfinite(value).all():
            raise ValueError(f"Nonfinite state at {name}")
    return result


def compare(a, b, key):
    if isinstance(a, dict):
        assert a.keys() == b.keys(), key
        for k in a:
            compare(a[k], b[k], f"{key}.{k}")
    elif isinstance(a, list):
        assert len(a) == len(b), key
        for k, (x,y) in enumerate(zip(a,b)):
            compare(x, y, f"{key}[{k}]")
    elif isinstance(a, float):
        np.testing.assert_allclose(a,b,atol=1e-14,rtol=1e-10,err_msg=key,equal_nan=False)
    else:
        assert a == b, key


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    original = read("../final_state.npz", "e54c86b7f95df5b13ae3a25e98d52cc5d0ab1fdf6552fa5c346527640e19a390")
    base = read("bf2_frozen.npz", "ce013157bf7b523e5354bb45b78eab25e1cb0f749b561ecf454428c4778caf30")
    joint = read("joint-results/joint.npz", "2d87c51bf610618c940ff748ccacc09cfc3ef683b0cf83087d2190f7f27adf19")
    angular = read("angular-results/angular.npz", "bea4cb4d270f688646122f4753b339494c970de16f6f1605e6cbe32da088cde5")
    combined = read("combined-results/combined.npz", "a0b1bf33f0b049824dd4ea8e73de718b4044a2156d598925d04bd7fc83a24ac1")
    assert original.keys() == {"uc","ec","p"}
    assert joint.keys() == base.keys() == original.keys() | {"w","bb","a","bc"}
    assert combined.keys() == angular.keys() == joint.keys() | {"theta"}
    for k in original:
        np.testing.assert_array_equal(original[k],base[k])
        np.testing.assert_array_equal(original[k],joint[k])
    for k in joint:
        np.testing.assert_array_equal(angular[k],base[k])
        np.testing.assert_array_equal(combined[k],joint[k])
    np.testing.assert_array_equal(combined["theta"],angular["theta"])
    np.testing.assert_array_equal(angular["theta"],
                                  json.loads((ROOT/"angular-results/angle_102743.json").read_text())["theta"])
    print("Verified all five checkpoint hashes and frozen arrays.")
    for folder, script, summary in [
        ("joint", "analyze", "summary"),
        ("joint", "confirm", "confirmation"),
        ("angular", "analyze", "summary"),
        ("angular", "mixing", "mixing"),
        ("combined", "validate", "summary"),
        ("combined", "matched", "matched"),
    ]:
        cwd = ROOT/(folder+"-results")
        data = subprocess.check_output([sys.executable,script+".py"], cwd=cwd, text=True)
        ref = cwd/(summary+".json")
        compare(json.loads(ref.read_text()),json.loads(data),ref.name)
        print("Reproduced",ref.relative_to(ROOT))
