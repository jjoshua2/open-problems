"""Check the Q-04 warm-up lengths and the parameter fingerprints on file."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

from audit_evidence import archived
import recheck
from replay_tuning import historical_moves

sys.path.insert(0, str(recheck.ROOT / "verifier"))
from qrec_verify import continuum as ct


def check_step(card):
    """Would the step-dependent loop continue at the end of this warm-up?"""
    model, cell_id = card["instance_id"].split("/")
    lattice, n, boundary, up, dn, rs = cell_id.split("_")
    n = int(n)
    if (model not in {"HEG2D", "HEG3D"} or boundary != "P" or int(up) + int(dn) != n
            or card["variant"] != "first" or card["moves"] != "all" or card["n_chains"] != 128
            or "C++ kernel" not in card.get("evaluator", "")):
        raise ValueError(f"Unexpected cell or protocol {cell_id}")
    step = card["step_bohr"]
    if not 0 < step < math.inf:
        raise ValueError(f"Invalid step in {cell_id}")
    cell = ct.make_cell(int(model[3]), lattice, int(up), int(dn), float(rs))
    actual = historical_moves(n, card["n_burn"])
    needed = ct.burn_moves(cell, step, max(ct.HEG["n_burn"], 20 * n), ct.HEG["burn_paths"])
    return dict(seed=card["seed"], reported=card["n_burn"], historical_moves=actual,
                step_bohr=step, threshold_at_step=needed, would_continue=actual < needed)


def check_checkpoint(row, state_hash, cache):
    """Hash validated NPZ leaves in the same order used by the archived scorer."""
    from qrec_verify.measure import state_hash as fingerprint
    from qrec_verify.external import load_npz_tree
    folder = cache / row["pr"] / row["weights_sha256"]
    recheck.inputs(row, folder)
    got = fingerprint(load_npz_tree(str(folder / "params.npz")))
    if state_hash != got:
        raise ValueError(f"Parameter mismatch for #{row['pr']}: {state_hash} vs {got}")
    return row["weights_sha256"]


def inventory(cache):
    rows = []
    for path in sorted((recheck.ROOT / "data").glob("Q-04*/entry.json")):
        run = archived(path.parent)
        if not run:
            continue
        key = run["pr"], run["instance"]
        matched = recheck.checkpoint(key[0], q04=True)
        current = recheck.checkpoint(key[0])
        sha = check_checkpoint(matched, run["state_hash"], cache)
        for seed in (run["seed_1"], run["seed_2"]):
            card = path.parent / f"score_{seed}.json"
            rows.append(dict(pr=int(key[0]), instance=key[1], **check_step(json.loads(card.read_text())),
                             state_hash=run["state_hash"], matched_checkpoint_sha256=sha,
                             replaced=sha != current["weights_sha256"], matched_code_commit=matched["code_commit"],
                             scorecard=str(card.relative_to(recheck.ROOT)), scorecard_sha256=recheck.digest(card)))
    if not rows:
        raise ValueError("No archived accelerated scorecards found")
    return sorted(rows, key=lambda r: r["pr"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qmbl-rechecks")
    args = p.parse_args()
    data = inventory(args.cache.resolve())
    w = csv.DictWriter(sys.stdout, list(data[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(data)
