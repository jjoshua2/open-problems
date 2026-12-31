"""Reconcile the submission with this archived pair. This does not run a scorer."""

import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CELL = "HEG3D/fcc_130_P_65_65_50"
VERIFIER = "8c6095d75d8e0f040ba64c93de4e01445baae49d"


def read(name):
    return json.loads((ROOT / (name + ".json")).read_text())


def check(plan, first, second, summary, old):
    assert plan["instance_id"] == CELL and plan["mode"] == "research"
    assert len(plan["seeds"]) == len(set(plan["seeds"])) == 2
    p = plan["provenance"]
    assert p["verifier_commit"] == VERIFIER and p["heg_spin_swaps"] is True
    assert (
        p["state_file_sha256"]
        == "0f6d376348995a517c5ba6f1b7a2cc9581c47618cfd4af36a1dd6cbb876f8081"
    )
    assert (
        p["checkpoint_sha256"]
        == "7c5cc34199e2111d7e562efbcf6b5b4e41a68090088bff3d8d5947916af9c522"
    )
    assert first["state_hash"] == second["state_hash"] == old["state_hash"]
    assert (
        old["status"] == "fail"
        and old["qualified"] is False
        and not old.get("spin_swaps")
    )
    assert any(
        g["name"] == "thermalisation" and g["status"] == "fail" for g in old["gates"]
    )
    for name in ("state_file_sha256", "instance_sha256", "checkpoint_sha256"):
        assert old["research"][name] == p[name]
    energies = []
    sigmas = []
    for index, (card, variant, moves, divisor) in enumerate(
        ((first, "first", "all", 1), (second, "second", "one", 130))
    ):
        assert card["seed"] == plan["seeds"][index] and card["seed"] != old["seed"]
        assert card["instance_id"] == CELL and card["research"] == p
        assert card["variant"] == variant and card["moves"] == moves
        assert card["evidence"] == "accelerated" and card["status"] == "warn"
        assert card["qualified"] is True and card["full_budget"] is True
        assert card["stop"] == "budget" and card["burn_cap_reached"] is False
        assert card["n_samples"] == card["budget_samples"] == 65536
        assert (card["n_chains"], card["n_steps"]) == (128, 512)
        assert (
            card["heg_crowding"]["verdict"] == "clear"
            and card["heg_spin_order"]["verdict"] == "settled"
        )
        swaps = card["spin_swaps"]
        assert swaps["per_sample"] == 16
        assert swaps["warm_up"]["tried"] * divisor == card["n_burn"]
        assert swaps["all"]["tried"] == swaps["warm_up"]["tried"] + 16 * 512
        kernel = card["heg_kernel"]
        assert kernel["name"] == "rounds3d" and kernel["verifier_commit"] == VERIFIER
        proof = kernel["check"]
        assert proof["pass"] is True and not proof["spared"]
        assert proof["rows"] == {
            "log_abs": 992,
            "phase": 992,
            "energy": 10,
            "t_lap": 10,
            "t_grad": 10,
            "recorded_t_lap": 256,
        }
        assert all(g["status"] in ("pass", "warn") for g in card["gates"])
        assert [g["name"] for g in card["gates"] if g["status"] == "warn"] == summary[
            "warnings"
        ][index]
        energies.append(card["energy_per_site"])
        sigmas.append(card["sigma_per_site"])
    assert (
        summary["passed"] is True
        and summary["verified"] is summary["claim_ready"] is False
    )
    assert summary["mode"] == summary["evidence"] == "accelerated"
    for k in [
        "problems",
        "unreliable_sigma_seeds",
        "burn_cap_seeds",
        "skipped_kernel_check_seeds",
    ]:
        assert summary[k] == []
    assert summary["nonfinite_fields_by_sampler"] == [{}, {}]
    assert all(s > 0 and math.isfinite(s) for s in sigmas)
    w = [s**-2 for s in sigmas]
    mean = sum(a * b for a, b in zip(energies, w)) / sum(w)
    sigma = sum(w) ** -0.5
    assert math.isclose(
        summary["agreement_sigmas"],
        abs(energies[0] - energies[1]) / math.hypot(*sigmas),
        rel_tol=1e-12,
    )
    assert math.isclose(summary["energy_per_site"], mean, rel_tol=1e-13)
    assert math.isclose(summary["sigma_per_site"], sigma, rel_tol=1e-13)
    return mean, sigma


def files(folder):
    # Exact metadata blob at 27d59f50 binds the source and checkpoint URLs.
    m = (folder / "metadata.yaml").read_bytes()
    assert (
        hashlib.sha1(f"blob {len(m)}\0".encode() + m).hexdigest()
        == "ce692b7995620bd7723ee230528eb92c0bfccde7"
    )
    p = read("plan")["provenance"]
    assert p["checkpoint_sha256"].encode() in m
    for file, key in [
        ("state.py", "state_file_sha256"),
        ("params.npz", "checkpoint_sha256"),
    ]:
        assert hashlib.sha256((folder / file).read_bytes()).hexdigest() == p[key]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    if len(sys.argv) > 1:
        files(Path(sys.argv[1]))
    print(
        check(
            *(
                read(name)
                for name in (
                    "plan",
                    "first",
                    "second",
                    "summary",
                    "first-without-exchanges",
                )
            )
        )
    )
