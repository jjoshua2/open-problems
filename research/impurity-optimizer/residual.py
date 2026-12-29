"""Probe the residual on one frozen state. Use the preview checkout on PYTHONPATH."""
import argparse
import json
from pathlib import Path
from qrec_verify import instance as I, mps as M, mps_blocks as B


def probe(state, card):
    inst = I.load(card["instance_id"])
    m = M.load(state, inst)
    assert m.sha256 == card["state_hash"]
    mpo = M.build_mpo(inst, m.order)
    plan = B.Plan(m.tensor, m.n_sites, mpo.W, m.basis, need_charge=True)
    e = B.contract(plan)["value"]
    assert abs(e - card["energy_total"]) < 1.e-10
    exact = card["variance_total"]
    assert exact > 0
    # Fresh draws. Compute mean |E_loc - E|^2 about the exact mean, both components.
    for seed in range(7701, 7717):
        s = M.sampling_check(inst, m, e, 512, seed, plan=plan)
        n = s["n_samples"]
        v = (n - 1) * (s["stderr_total"]**2 + s["imag_stderr"]**2)
        v += (s["mean_total"] - e)**2 + s["imag_mean"]**2
        print(json.dumps(dict(state=m.sha256, residual_squared=exact, sampled=v, ratio=v/exact,
                              sampling=s), allow_nan=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("state")
    parser.add_argument("card", type=Path)
    args = parser.parse_args()
    probe(args.state, json.loads(args.card.read_text()))
