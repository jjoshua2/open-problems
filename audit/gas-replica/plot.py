"""Small diagnostics for the index. Run from the directory containing bcc and fcc."""

from pathlib import Path
import json
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ink = "#162F43"
teal = "#007C74"
blue = "#435E9B"
gray = "#516578"
grid = "#D8E1E5"


def load(path):
    return json.loads(Path(path).read_text())


def draw():
    b = load("bcc/parent.json")
    a = load("fcc/ratio.json")
    h = load("fcc/trajectory.json")
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.labelcolor": gray,
            "text.color": ink,
            "xtick.color": gray,
            "ytick.color": ink,
            "font.family": "DejaVu Sans",
            "axes.edgecolor": grid,
        }
    )
    fig, (ax, ay) = plt.subplots(
        1, 2, figsize=(11.6, 4.65), gridspec_kw={"width_ratios": [0.93, 1.2]}
    )
    fig.subplots_adjust(left=0.145, right=0.972, wspace=0.32, top=0.77, bottom=0.25)
    for p, title, detail in [
        (
            ax,
            "BCC 64   /   Parent minus trial",
            "Positive values favor the joint fit, in µHa/e.",
        ),
        (ay, "FCC 136   /   Signed ratio", "Split R-hat for increasing chain lengths."),
    ]:
        p.text(0, 1.27, title, fontsize=14, fontweight="bold", transform=p.transAxes)
        p.text(0, 1.15, detail, fontsize=10.5, transform=p.transAxes, color=gray)
        p.spines[["top", "right", "left", "bottom"]].set_visible(False)
        p.tick_params(length=0, pad=7)
        p.set_axisbelow(True)
    y = list(range(6))
    ax.set_yticks(
        y,
        [
            "Earlier joint",
            "New parent",
            "Seed 1",
            "Seed 2",
            "Lattice start",
            "Uniform start",
        ],
    )
    ax.set_ylim(5.5, -0.5)
    ax.grid(axis="x", color=grid, lw=0.8)
    ax.axvline(0, color=ink, ls="--", lw=1)
    ax.axhspan(0.55, 1.45, color="#E9F6F2", zorder=-1)
    points = [b["previous"]]
    for v in [b["controls"]] + [
        b["groups"][k] for k in ["a", "b", "ordered", "uniform"]
    ]:
        points.append([v["raw"]["value"], v["raw"]["se"]])
    for j, (mu, se) in enumerate(points):
        ax.errorbar(
            mu,
            j,
            xerr=se,
            color=blue if j == 0 else teal if j == 1 else gray,
            marker="o",
            elinewidth=2.2,
            capsize=4,
            markersize=8 if j < 2 else 5,
        )
    ax.set_xlim(
        min(-0.012, min(x - y for x, y in points) - 0.012),
        max(x + y for x, y in points) + 0.012,
    )
    ax.locator_params(axis="x", nbins=5)
    ax.text(
        0,
        -0.27,
        "Bars show one chain jackknife SE. The last four",
        transform=ax.transAxes,
        fontsize=9.4,
        color=gray,
    )
    ax.text(
        0,
        -0.36,
        "rows split the same parent run two ways.",
        transform=ax.transAxes,
        fontsize=9.4,
        color=gray,
    )
    ay.grid(axis="y", color=grid, lw=0.8)
    ay.axhline(1.01, color=ink, ls=":", lw=1.5)
    for data, k, c, name, style, mark in [
        (a, "control", blue, "Original", "-", "o"),
        (a, "exchange", teal, "Swaps", "-", "o"),
        (h, "swap", teal, "Swaps, fresh", "--", "s"),
        (h, "trajectory", "#B04419", "Swaps + HMC", "--", "s"),
    ]:
        r = data[k]["rhat_prefix"]
        ay.plot(
            list(map(int, r.keys())),
            list(r.values()),
            marker=mark,
            color=c,
            label=name,
            lw=2,
            linestyle=style,
            ms=4.5,
        )
    ay.set_xticks([32, 96, 160, 224, 288, 320])
    ay.set_xlim(24, 328)
    ay.set_ylim(bottom=0.997)
    ay.legend(
        ncol=2,
        loc="upper right",
        frameon=True,
        facecolor="white",
        edgecolor="white",
        fontsize=9.3,
    )
    ay.text(
        0,
        -0.27,
        "Cycles per chain. Solid lines share 24 starts, dashed",
        transform=ay.transAxes,
        fontsize=9.4,
        color=gray,
    )
    ay.text(
        0,
        -0.36,
        "lines share 16 new starts. The dotted line marks 1.01.",
        transform=ay.transAxes,
        fontsize=9.4,
        color=gray,
    )
    fig.savefig("checks.png", dpi=145, metadata={"Software": "matplotlib"})


if __name__ == "__main__":
    draw()
