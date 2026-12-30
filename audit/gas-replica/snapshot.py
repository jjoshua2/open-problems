"""Replay the six-row evidence update from the frozen Dec 30 index (d36d93ec).

Run in a disposable worktree. No HTTP calls. Reuse only existing targets.
"""

from pathlib import Path
import contextlib
import csv
import io
import sys
from statistics import median

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "library"))
import progress
import results

bad = "sampling with unreliable sigma"
strict = "log/2026-12-30-X-rounds-fcc-strict-recheck-CLAUDE.md"
spin = "log/2026-12-30-X-rounds-fcc-spin-recheck-CLAUDE.md"
plain = "log/2026-12-24-X-q15-checks-232-274-CLAUDE.md"
# PR, exact cell, settled own estimate, and a stronger alternative if known.
cases = {
    "550": ("178_P_89_89_80", "-9435.01 ± 0.36", ""),
    "564": ("226_P_113_113_40", "-17592.63 ± 1.45", " Use plain #496."),
    "565": ("226_P_113_113_50", "-14455.44 ± 0.71", ""),
    "576": (
        "274_P_137_137_40",
        "-17602.50 ± 1.09",
        f" See the [plain pair]({plain}) at −17605.58 ± 0.17 with warnings.",
    ),
    "577": ("274_P_137_137_50", "-14444.50 ± 0.63", ""),
    "626": ("244_P_183_61_50", "-14431.22 ± 1.23", " Use plain #613."),
}
ids = {k: "HEG3D/fcc_" + v[0] for k, v in cases.items()}
alternatives = {"564": "496", "626": "613"}


def write(name, rows):
    # Preserve optional quoting outside the six cells.
    path = ROOT / "data" / name
    lines = path.read_text().splitlines(keepends=True)
    assert len(lines) == len(rows) + 1
    out = io.StringIO()
    w = csv.DictWriter(out, rows[0], lineterminator="\n")
    out.write(lines[0])
    for r, line in zip(rows, lines[1:]):
        if r["instance_id"] in ids.values() and (
            name != "entries.csv" or r["pr"] in ids
        ):
            w.writerow(r)
        else:
            assert next(csv.reader([line])) == list(r.values())
            out.write(line)
    path.write_text(out.getvalue())


def draw(rows):
    # Preserve the map's date. The CSV has rounded percentages.
    # Reconstruct the original full precision where the reference is unchanged.
    data = []
    for r in rows:
        if str(r["lower_by_2_sigma"]) != "True":
            continue
        g = float(r["lower_by_percent"])
        if r["listed_energy"] and r["stage"] != "official":
            ref = float(r["listed_energy"])
            x = 100 * (ref - float(r["our_energy"])) / abs(ref)
            if float(f"{x:.4g}") == g:
                g = x
        data.append(dict(r, lower_by_percent=g, lower_by_2_sigma=True))
    for mode, c in [("light", progress.LIGHT), ("dark", progress.DARK)]:
        progress.draw_gains(data, c, ROOT / f"figures/progress-gains-{mode}.svg")
    print(
        "HEG3D median",
        format(
            median(r["lower_by_percent"] for r in data if r["family"] == "HEG3D"), ".2g"
        ),
    )


def refresh():
    entries = results.read("entries.csv")
    ours = progress.ours()
    rows = results.read("progress.csv")
    refs = {r["instance_id"]: r for r in rows}
    targets = []
    for pr, i in ids.items():
        (r,) = [
            r
            for r in entries
            if r["pr"] == pr and r["instance_id"] == i and r["team"] == progress.US
        ]
        assert r["checks"] in ("own sampling", bad) and not r["full_energy"]
        _, correction, note = cases[pr]
        log = spin if pr == "626" else strict
        original = f"{float(r['energy']) * 1e6:.2f} ± {float(r['sigma']) * 1e6:.2f}"
        assert any(
            original in line and correction in line
            for line in (ROOT / log).read_text().splitlines()
        )
        r.update(
            checks=bad,
            log=log,
            note=(
                f"**Spin order had not settled.** Nominal {original}. Fresh own sampling gave {correction} µHa/e. Independent scoring pending."
                + note
            ).rstrip("."),
        )
        row = ours[i]
        assert row["pr"] in (pr, alternatives.get(pr)) and row["status"] == "entered"
        if pr in alternatives:
            (a,) = [
                a
                for a in entries
                if a["pr"] == alternatives[pr]
                and a["instance_id"] == i
                and a["team"] == progress.US
            ]
            assert a["checks"] == "full x2, own code" and float(
                a["energy"]
            ) * 1e6 < float(correction.split()[0])
            row.update(
                energy=a["energy"],
                sigma=a["sigma"],
                evidence="accelerated",
                pr=a["pr"],
                source=a["log"],
            )
        else:
            assert r["energy"] == row["energy"] and r["sigma"] == row["sigma"]
            row.update(evidence=bad, source=log)
        old = refs[i]
        assert (
            old["stage"] == "entered"
            and old["verifier_can_score"] == "True"
            and not old["entry_by_others"]
        )
        assert old["pr"] in (pr, row["pr"]) and old["family"] == "HEG3D"
        assert not any(a["instance_id"] == i for a in results.read("official.csv"))
        targets.append(
            dict(
                instance_id=i,
                model=old["family"],
                verifier=dict(supported=True),
                best_variational=dict(
                    energy_per_site=float(old["listed_energy"]),
                    sigma_per_site=float(old["listed_sigma"]),
                ),
            )
        )
    write("entries.csv", entries)
    write("our-results.csv", list(ours.values()))
    with contextlib.redirect_stderr(io.StringIO()) as err:
        selected = progress.table(dict(targets=targets, entries=[]))
    assert len(selected) == 6 and all(
        i not in err.getvalue().split(", ") for i in ids.values()
    )
    for r in selected:
        assert (r["lower_by_2_sigma"] is None) == (r["evidence"] == bad)
        r["lower_by_percent"] = format(r["lower_by_percent"], ".4g")
        refs[r["instance_id"]].update(r)
    write("progress.csv", rows)
    results.main()
    draw(rows)
    cells = (ROOT / "RESULTS.md").read_text().splitlines()
    for pr, i in ids.items():
        (line,) = [x for x in cells if x.startswith("| " + i.split("/")[1] + " |")]
        assert f"[#{pr}]" in line and "| unreliable |" in line and cases[pr][1] in line


if __name__ == "__main__":
    refresh()
