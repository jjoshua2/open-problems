"""Compile the direct scans, matched gaps and diagnostics. Energies in microhartree/e."""

from pathlib import Path
from plane import data, out
from combine import equal, diff
from results import audit


def name(n, r, tw, k):
    if r != 32:
        return f"{k[0]}{n}{k[1]}{r}t{tw}"
    if k[0] == "c":
        if n == 64:
            return "next" + k[1] + ("11" if tw == "11" else "")
        return "test" + k[1] + tw
    if n == 64 and tw == "11":
        return "g64P32t11"
    return "gas" + k[1] + "B" + ("64" if n == 64 else tw)


def stage(n, r, fluid=False, extra=False):
    tags = ["cP", "cS"] + (["gP", "gS", "gH"] if fluid else [])
    obs, keys, contrasts = {}, {}, {}
    for tw in ["10", "11"] if n == 128 else ["10"]:
        other = "10" if tw == "11" else "11"
        ids = {k: name(n, r, tw, k) for k in tags}
        for k, v in ids.items():
            d = data(v)
            assert (d["n"], d["rs"], d["tw"], d["valid"]) == (n, r, int(tw[-1]), True)
        t = {k: data(v)["E"] for k, v in ids.items()}
        for k in ["c", "g"] if extra else ["c"]:
            key = name(n, r, other, k + "P")
            w = data("locked_" + key)
            assert w["final"] == [1, int(tw[-1])] and w["source"] == key
            ids[k + "W"] = key
            t[k + "W"] = w["energy"]
            t[k + "Cost"] = w["cost"]
        if r != 32:
            for k in tags:
                t["law" + k] = data("law_" + ids[k])["saving"]
        obs[tw] = t
        keys[tw] = ids
    if n == 128:
        obs["mean"] = {k: equal(obs["10"][k], obs["11"][k]) for k in obs["10"]}
    for tw, t in obs.items():
        v = {}
        for k in tags[1:] + ["cW"] + (["gW"] if extra else []):
            v[k + "-cP"] = (
                t["cCost"] if k == "cW" and tw == "mean" else diff(t[k], t["cP"])
            )
        if fluid:
            v["gP-cW"] = diff(t["gP"], t["cW"])
            v["gP-cS"] = diff(t["gP"], t["cS"])
        if extra:
            v["gW-cW"] = diff(t["gW"], t["cW"])
            v["gW-gP"] = t["gCost"] if tw == "mean" else diff(t["gW"], t["gP"])
        contrasts[tw] = v
    return dict(n=n, rs=r, keys=keys, estimates=obs, contrasts=contrasts)


def number(x):
    return f"{x[0]:.2f} ± {x[1]:.2f}".replace("-", "−")


def tab(title, header, rows):
    return (
        [
            f"## {title}",
            "",
            "| " + " | ".join(header) + " |",
            "|" + "|".join(["---"] + ["---:"] * (len(header) - 1)) + "|",
        ]
        + ["| " + " | ".join(r) + " |" for r in rows]
        + [""]
    )


def main(mode):
    fluid = mode != "solid"
    extra = mode == "full"
    stages = {}
    runs = {}
    table = []
    gap = []
    law = []
    for r in (30, 31, 32, 33):
        for n in (64, 128):
            d = stage(n, r, fluid, extra)
            stages[f"{n}_{r}"] = d
            for m in d["keys"].values():
                for key in m.values():
                    if key not in runs:
                        runs[key] = audit(key)
            for t, a in d["estimates"].items():
                head = [str(r), str(n), t]
                cols = (
                    ["cP", "cS", "cW"]
                    + (["gP", "gS", "gH"] if fluid else [])
                    + (["gW"] if extra else [])
                )
                table.append(head + [number(a[k]) for k in cols])
                delta = d["contrasts"][t]
                if t == ("mean" if n == 128 else "10"):
                    gap.append(
                        head
                        + [
                            number(delta[k])
                            for k in ["cS-cP", "cW-cP"]
                            + (["gP-cP", "gP-cS", "gP-cW"] if fluid else [])
                            + (["gW-cW"] if extra else [])
                        ]
                    )
                    if r != 32:
                        law.append(
                            head
                            + [
                                number(a["law" + k])
                                for k in ["cP", "cS"]
                                + (["gP", "gS", "gH"] if fluid else [])
                            ]
                        )
    assert len({v["seed"] for v in runs.values()}) == len(runs)
    warnings = {k: v["warnings"] for k, v in runs.items() if v["warnings"]}
    out("survey_" + mode, dict(stages=stages, runs=runs, warnings=warnings))
    head = ["rs", "N", "twist"]
    note = [
        "# Direct triangular scan",
        "",
        "The [later capped-fluid confirmation](findings.md) changes the 128/30 ranking. This table preserves the earlier frozen-node scan.",
        "",
        "Entries are µHa per electron with one chain jackknife SE. P is fully polarized, S is the projected collinear stripe in the crystal or a doubly occupied spin singlet in the fluid, H is the half-polarized fluid, W is the normalized winding singlet. All labels use the final twist. A mean gives equal weight to 10 and 11. Column prefixes c and g denote the crystal and gas.",
        "",
        "Use the first 32 test of the third crystal step for the scan. The [independent repeat](data/comparison3.json) and [pooled estimates](data/final32.json) are separate. At 64 the crystal uses two updates. The fluid received one update with the smaller density mesh. These budgets differ. At 30, 31 and 33 the nodes are transferred and the scalar density response is fitted separately on shared 32 samples. All displayed absolute energies use fresh direct chains at their own density. Winding costs share their parent chains.",
        "",
    ]
    note += tab("Energy", head + cols, table)
    note += [
        "Positive gaps favor the subtracted state. The equal-twist winding comparison uses paired costs, while a single final twist compares independent parent banks.",
        "",
    ]
    note += tab(
        "Matched energy gaps",
        head
        + ["cS−cP", "cW−cP"]
        + (["gP−cP", "gP−cS", "gP−cW"] if fluid else [])
        + (["gW−cW"] if extra else []),
        gap,
    )
    note += [
        "Positive savings mean the target-specific coefficients improved the square-root transfer. These paired differences share configurations with the absolute energies.",
        "",
    ]
    note += tab(
        "Scalar response saving",
        head + ["cP", "cS"] + (["gP", "gS", "gH"] if fluid else []),
        law,
    )
    note += [
        f"[Parameters, chain diagnostics and warnings](data/survey_{mode}.json) cover {len(runs)} direct jobs. The automatic warning list flags absolute energy start or time differences, kinetic balance or regularized residuals exceeding two standard errors in an individual job. No job is removed solely for exceeding that threshold.",
        "",
    ]
    Path("day/scan.md").write_text("\n".join(note))
    print(
        "Jobs",
        len(runs),
        "warnings",
        warnings,
        "seconds",
        sum(r["seconds"] for r in runs.values()),
    )
    for v in gap:
        print(*v)


if __name__ == "__main__":
    import sys

    main(sys.argv[1] if len(sys.argv) > 1 else "full")
