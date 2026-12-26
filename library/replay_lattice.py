"""Compare the archived #64 and #85 seeds after 1 and 256 actual sweeps.

Run the pinned research collector directly. These sensitivity experiments
deliberately do not create scorecards and must never be combined as a pair.
Use --proposal-528 for the separate #85 measurements in the QMBL proposal.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import recheck

# Energy/site, sigma/site from the submitted log.txt at the closed_inputs.csv pins.
ARCHIVED = {
    64: {171217: (-0.6454700279002904, 0.00040111247831073994),
         171218: (-0.6461738731066606, 0.00038056022486594303)},
    85: {601: (-0.19889474420955774, 0.000252111921710842),
         602: (-0.19893917328392985, 0.00023225861783604898)},
}


PROPOSAL = "b27040f56418b01ebed576565530a0c29e447d1c"
RESULT_BLOB = "b7f61205559685d4b4dfe0e46ec2f40cd13bd5e6"


def reference(pr, proposal=False):
    if not proposal:
        return ARCHIVED[pr]
    if pr != 85:
        raise ValueError("Only #85 has a proposal replay in this experiment")
    path = recheck.check(recheck.Q04.parent / "proposal_85.json",
                         "d2bf70fe51f6d967e867a9d28b631c6a1b2e61dca8d060589a97c2eb4d2efda2")
    doc = json.loads(path.read_text())
    cards = doc["measurements"]
    if (doc["instance_id"] != recheck.checkpoint(pr)["instance"] or len(cards) != 2
            or len({c["seed"] for c in cards}) != 2
            or not all(c["state_hash"] == "ecfd1bf158bc4733" and c["variant"] == "first"
                       and c["n_samples"] == 131072 for c in cards)):
        raise ValueError("Invalid #528 measurements")
    return {c["seed"]: (c["energy_per_site"], c["sigma_per_site"]) for c in cards}


def run(pr, seed, burn, work, cache, chunk=None, proposal=False):
    archived = reference(pr, proposal)
    if seed not in archived or burn not in (1, 256):
        raise ValueError("Expected an archived seed and one of the two warm-ups")
    row = recheck.checkpoint(pr)
    args = recheck.inputs(row, (cache / str(pr) / row["weights_sha256"]).resolve())
    inst = json.loads(Path(args[1]).read_text())
    sys.path.insert(0, str(recheck.ROOT))
    import verify
    revision = verify.bundle_revision()
    sys.path.insert(0, str(verify.BUNDLE))
    import jax
    import numpy as np
    from qrec_verify import external, score, measure, research
    jax.config.update("jax_enable_x64", True)
    budget = 8192 if pr == 64 else 131072
    if chunk is None:
        chunk = 512 if pr == 64 else 4096
    if chunk < 1:
        raise ValueError("Expected a positive batch size")
    energy, sigma = archived[seed]
    result = dict(diagnostic_only=True, claim_ready=False, pr=pr, seed=seed, requested_sweeps=burn,
                  instance=inst["instance_id"], instance_sha256=row["instance_sha256"],
                  weights_sha256=row["weights_sha256"], state_sha256=row["state_sha256"],
                  verifier=revision, source_sha256=research.source_digest(), dependencies=research.versions(),
                  variant="first", chunk=chunk, samples=budget,
                  archived_energy=energy, archived_sigma=sigma)
    if proposal:
        result.update(proposal_commit=PROPOSAL, result_blob=RESULT_BLOB)
    work.mkdir(parents=True, exist_ok=False)
    (work / "plan.json").write_text(json.dumps(result, indent=2) + "\n")
    system = score.Hm.build(inst)
    sampler = score.default_sampler(system, inst)
    state = external.load_state(args[3], args[5], inst, read_only=[str(work)])
    try:
        result["state_hash"] = measure.state_hash(state.variables)
        if proposal and result["state_hash"] != "ecfd1bf158bc4733":
            raise ValueError("Wrong state for the proposed remeasurement")
        series = score.collect_adaptive(
            system, state.model, state.variables, sampler, seed=seed, n_burn=burn,
            block=32, min_samples=budget, sigma_target_total=None, max_seconds=21600,
            chunk_size=chunk, per_site=score.I.per_site_divisor(inst))
    finally:
        state.close()
    values = np.asarray(series["e_loc"])
    if (series["n_burn"] != burn or values.shape != (64, budget // 64)
            or not series["repeat_check"]["pass"] or not series["kernel_checks"]
            or not all(k["pass"] for k in series["kernel_checks"])):
        raise ValueError("Incomplete series or failed local-energy checks")
    card = measure.scorecard(inst, series)
    e, s = card["energy_per_site"], card["sigma_per_site"]
    result.update(sweeps=series["n_burn"], chains=len(values), status=card["status"], stop=series["stop"],
                  energy=e, sigma=s, energy_matches=math.isclose(e, energy, rel_tol=0, abs_tol=1e-12),
                  sigma_matches=math.isclose(s, sigma, rel_tol=0, abs_tol=1e-12),
                  blocks_per_site=(values.real.reshape(64, -1, 32).mean((0, 2)) /
                                   score.I.per_site_divisor(inst)).tolist(),
                  max_imag=series["imag_max"], local_energy_checks=series["kernel_checks"],
                  repeat_check=series["repeat_check"], wall_seconds=series["wall_s"],
                  series_sha256=hashlib.sha256(values.tobytes()).hexdigest(),
                  warnings=[g["name"] for g in card["gates"] if g["status"] == "warn"],
                  failures=[g["name"] for g in card["gates"] if g["status"] == "fail"])
    (work / "diagnostic.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(pr, seed, burn, e, s, result["energy_matches"], result["sigma_matches"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pr", type=int, choices=sorted(ARCHIVED))
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--proposal-528", action="store_true", help="Use the distinct QMBL #528 seeds on #85")
    p.add_argument("--burn", type=int, required=True, choices=(1, 256))
    p.add_argument("--chunk-size", type=int, help="Local-energy batch size (512 on #64, 4096 on #85)")
    p.add_argument("--dir", type=Path, required=True)
    p.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qmbl-rechecks")
    a = p.parse_args()
    run(a.pr, a.seed, a.burn, a.dir.resolve(), a.cache, a.chunk_size, a.proposal_528)
