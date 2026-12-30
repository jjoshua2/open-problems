"""Replay the #645 timing and value reconciliation from the exact public files."""

import ast
import hashlib
import json
from pathlib import Path
import math
import re
import sys


def read(name, git_hash):
    b = Path(name).read_bytes()
    assert hashlib.sha1(f"blob {len(b)}\0".encode() + b).hexdigest() == git_hash
    return b.decode()


def check(metadata_path, log_path, source_path, checkpoint):
    metadata = read(metadata_path, "074b267d8afe3955c951e4c2f1c36ab66fbe9dba")
    log = read(log_path, "860550b8874001dd1604eb571389c86a13c54bfa")
    state = hashlib.sha256(Path(source_path).read_bytes()).hexdigest()
    weights = hashlib.sha256(Path(checkpoint).read_bytes()).hexdigest()
    assert state == "f57904a45547d6970ca49a37ef92b1808339f8e48b7555dfa1fad9712f490e6d"
    assert weights == "82da68306e82d41947f9e4f2f4afe8d5243ae432ff274d1d288a489d21361dd4"
    instance = "HEG3D/fcc_184_P_161_23_80"
    assert (
        f'instance: "{instance}"' in metadata
        and f'checkpoint_sha256: "{weights}"' in metadata
    )
    parts = log.split("== accelerated run:")[1:]
    assert len(parts) == 2 and "samples: 131072" in metadata
    runs = []
    for i, (part, kind) in enumerate(zip(parts, ["all-electron", "one-electron"]), 1):
        assert instance in part and f"seed {i}" in part and kind in part
        (raw,) = [
            ast.literal_eval(s)
            for s in part.splitlines()
            if s.startswith("{'energy_per_site'")
        ]
        assert raw["qualified"] and raw["status"] == "warn"
        assert "on 32 samples" in part and "rhat warn" in part and "modes warn" in part
        (sampling,) = re.findall(r"^65536 E .*? (\d+)s$", part, re.M)
        closing = dict(re.findall(r"^gate (\w+) (\d+)s$", part, re.M))
        assert len(closing) == 5
        runs.append(
            dict(
                seed=i,
                kind=kind,
                energy=raw["energy_per_site"] * 1e6,
                sigma=raw["sigma_per_site"] * 1e6,
                sampling_s=int(sampling),
                closing_s=sum(map(int, closing.values())),
                gates=closing,
            )
        )
    w = [t["sigma"] ** -2 for t in runs]
    mean = sum(t["energy"] * v for t, v in zip(runs, w)) / sum(w)
    se = 1 / math.sqrt(sum(w))
    assert f"energy_per_site: {mean / 1e6:.8f}" in metadata
    assert f"sigma_per_site: {se / 1e6:.8f}" in metadata
    return dict(
        instance=instance,
        state=state,
        weights=weights,
        runs=runs,
        mean=mean,
        sigma=se,
        stage_hours=sum(r["sampling_s"] + r["closing_s"] for r in runs) / 3600,
    )


if __name__ == "__main__":
    print(json.dumps(check(*sys.argv[1:]), indent=2))
