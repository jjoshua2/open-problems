#!/usr/bin/env python3
"""O-17 main run: pilot-freeze map, then matched-seed native vs end-to-end."""
import json, math, time, pathlib
import numpy as np
from jax import random
import o17

OUT = pathlib.Path("results.json")
if OUT.exists():
    res = json.loads(OUT.read_text())
    res.setdefault("seeds", [])
else:
    res = {"system": {"N": o17.N, "rs": o17.RS, "L": o17.L, "steps": 250,
                      "walkers": 160, "subset": 64, "lr": 0.012},
           "pilot": [], "seeds": []}
t0 = time.time()
def log(*a):
    print(f"[{time.time()-t0:7.0f}s]", *a, flush=True)
def save():
    OUT.write_text(json.dumps(res, indent=1))

# ---- pilot: coarse scan on one untrained seed, freeze lowest-E combo ----
if "frozen_map" in res:
    MAP_A = res["frozen_map"]["map_a"]; OUT_C = res["frozen_map"]["out_c"]
    log(f"resuming with frozen map_a={MAP_A} out_c={OUT_C}, {len(res['seeds'])} seeds done")
else:
    p_pilot = o17.init_params(random.PRNGKey(101))
    e_nat, se_nat, _ = o17.evaluate(p_pilot, random.PRNGKey(102), False,
                                    walkers=128, burn=40, sweeps=60, nblocks=6, eloc_walkers=64)
    log(f"pilot native untrained E/e={e_nat:.5f} +- {se_nat:.5f}")
    res["pilot_native"] = [e_nat, se_nat]
    best = None
    for a in (0.03, 0.055, 0.09):
        for c in (0.0, -0.2, -0.35, -0.6):
            e, se, _ = o17.evaluate(p_pilot, random.PRNGKey(103), True,
                                    walkers=128, burn=40, sweeps=60, nblocks=6,
                                    eloc_walkers=64, map_a=a, out_c=c)
            log(f"pilot MAP_A={a} OUT_C={c} composed E/e={e:.5f} +- {se:.5f} gain={e_nat-e:+.5f}")
            res["pilot"].append({"map_a": a, "out_c": c, "E": e, "se": se})
            if best is None or e < best[0]:
                best = (e, a, c)
            save()
    _, MAP_A, OUT_C = best
    res["frozen_map"] = {"map_a": MAP_A, "out_c": OUT_C, "map_w": o17.MAP_W,
                         "out_w": o17.OUT_W, "steps": o17.MAP_STEPS}
    log(f"frozen map_a={MAP_A} out_c={OUT_C}")
    save()

# ---- matched seeds ----
SEEDS = [1, 2, 3, 4, 5]
done_seeds={e['seed'] for e in res['seeds']}
for seed in SEEDS:
    if seed in done_seeds: continue
    entry = {"seed": seed}
    p0 = o17.init_params(random.PRNGKey(1000+seed))
    # untrained reference (small budget)
    e, se, _ = o17.evaluate(p0, random.PRNGKey(2000+seed), True, walkers=128,
                            burn=40, sweeps=60, nblocks=6, eloc_walkers=64,
                            map_a=MAP_A, out_c=OUT_C)
    entry["untrained_composed"] = [e, se]; log(seed, "untrained composed", round(e,5), round(se,5))
    # arm A: native train, then compose
    p_nat, hist_a, sig_a = o17.train(p0, random.PRNGKey(3000+seed), False,
                                     map_a=MAP_A, out_c=OUT_C)
    entry["hist_native"] = hist_a; entry["sigma_native"] = sig_a
    log(seed, "native train done, hist", [(h[0], round(h[1],4)) for h in hist_a])
    # arm B: end-to-end train through map (same init, matched budget)
    p_e2e, hist_b, sig_b = o17.train(p0, random.PRNGKey(3000+seed), True,
                                     map_a=MAP_A, out_c=OUT_C)
    entry["hist_e2e"] = hist_b; entry["sigma_e2e"] = sig_b
    log(seed, "e2e train done, hist", [(h[0], round(h[1],4)) for h in hist_b])
    # held-out evaluation, fresh chains, primary composed comparison
    for name, p, comp in [("native_composed", p_nat, True),
                          ("e2e_composed", p_e2e, True),
                          ("native_native", p_nat, False),
                          ("e2e_native", p_e2e, False)]:
        e, se, _ = o17.evaluate(p, random.PRNGKey(4000+seed), comp,
                                walkers=256, burn=60, sweeps=200, nblocks=20,
                                eloc_walkers=128, map_a=MAP_A, out_c=OUT_C)
        entry[name] = [e, se]
        log(seed, name, round(e,5), "+-", round(se,5))
    entry["paired_diff_e2e_minus_native_composed"] = entry["e2e_composed"][0] - entry["native_composed"][0]
    # compression/start check on first two seeds: compressed start, composed eval
    if seed <= 2:
        rng = np.random.default_rng(seed)
        x0 = (0.35*o17.L*rng.random((256, o17.N, 2)) + 0.3*o17.L)
        for name, p in [("native_composed_compressed_start", p_nat),
                        ("e2e_composed_compressed_start", p_e2e)]:
            e, se, _ = o17.evaluate(p, random.PRNGKey(5000+seed), True,
                                    walkers=256, burn=60, sweeps=100, nblocks=10,
                                    eloc_walkers=128, map_a=MAP_A, out_c=OUT_C,
                                    x0=x0)
            entry[name] = [e, se]
            log(seed, name, round(e,5), "+-", round(se,5))
    # save params for reproducibility
    np.savez(f"params_seed{seed}.npz",
             native=np.array(o17.flatten(p_nat)[0]),
             e2e=np.array(o17.flatten(p_e2e)[0]),
             init=np.array(o17.flatten(p0)[0]))
    res["seeds"].append(entry); save()

diffs = np.array([s["paired_diff_e2e_minus_native_composed"] for s in res["seeds"]])
res["summary"] = {
    "diffs_e2e_minus_native_composed_per_e": diffs.tolist(),
    "mean_diff": float(diffs.mean()),
    "se_diff": float(diffs.std(ddof=1)/math.sqrt(len(diffs))),
    "mean_native_composed": float(np.mean([s["native_composed"][0] for s in res["seeds"]])),
    "mean_e2e_composed": float(np.mean([s["e2e_composed"][0] for s in res["seeds"]])),
    "mean_untrained_composed": float(np.mean([s["untrained_composed"][0] for s in res["seeds"]])),
}
save()
log("SUMMARY", json.dumps(res["summary"], indent=1))
