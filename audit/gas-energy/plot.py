"""Render paired and independent effects on the same microhartree scale."""

from pathlib import Path
import json
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

root = Path(__file__).resolve().parent
data = [
    json.loads((root / cell / "report.json").read_text())
    for cell in ["bcc", "screen", "fcc"]
]
b, s, f = data


def matched(g):
    return g["raw"], max(g["se"], g["influence"]["sigma_blocking"])


def direct(g):
    return g["gain"], g["se"]


def liquid(d):
    return d["summary"]["contrasts"]["all"]["gain"]["raw"], d["gain_se"]


def replicate(k):
    g = f["parts"][k]["gain"]
    return g["raw"], g["se"]


rows = [
    (
        "BCC 64   /   rₛ 100",
        [
            ("Direct, fresh chains", direct(b["comparison"]), False),
            ("Trial vs #457 quote", direct(b["joint_vs_457"]), False),
            ("Paired on parent", matched(b["parent"]["cross"]["all"]["gain"]), True),
            ("Paired on trial", matched(b["joint"]["cross"]["all"]["gain"]), True),
        ],
    ),
    (
        "FCC 136   /   rₛ 30",
        [
            ("Paired screen", liquid(s), False),
            ("Paired confirmation", liquid(f), True),
            ("Replicate 1 (16 chains)", replicate("seed1"), False),
            ("Replicate 2 (16 chains)", replicate("seed2"), False),
        ],
    ),
]
dark = "#102C3F"
mute = "#536D7B"
teal = "#00786E"
fig, axes = plt.subplots(2, 1, figsize=(10.6, 6.8), dpi=160)
fig.subplots_adjust(left=0.29, right=0.76, top=0.80, bottom=0.16, hspace=0.56)
fig.text(
    0.037,
    0.938,
    "How much lower is the trial energy?",
    fontsize=21,
    weight="bold",
    color=dark,
)
fig.text(
    0.039,
    0.887,
    "Positive favors the trial. Lines span ±1 nominal standard error, in µHa per electron.",
    fontsize=12,
    color=mute,
)
for ax, (title, points) in zip(axes, rows):
    ax.text(
        -0.535,
        1.055,
        title,
        fontsize=13,
        weight="bold",
        color=dark,
        transform=ax.transAxes,
    )
    ax.set_xlim(-0.081, 0.141)
    ax.set_ylim(-0.65, 3.7)
    ax.set_xticks([-0.05, 0, 0.05, 0.1])
    ax.xaxis.set_major_formatter(
        FuncFormatter(lambda x, pos: f"{x:+.2f}" if x else "0")
    )
    ax.grid(axis="x", color="#D5E3E7", lw=0.8)
    ax.axvline(0, color=mute, lw=1.3)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, colors=mute, labelsize=10)
    ax.set_yticks([])
    for j, (name, (value, se), key) in enumerate(points):
        y = 3 - j
        col = teal if key else dark
        ax.text(
            -0.535,
            y,
            name,
            fontsize=11,
            va="center",
            color=col,
            transform=ax.get_yaxis_transform(),
        )
        ax.errorbar(
            value, y, xerr=se, fmt="o", color=col, capsize=4, lw=2.5, markersize=7
        )
        ax.text(
            1.015,
            y,
            f"{value:+.4f} ± {se:.4f}",
            fontsize=11,
            va="center",
            color=col,
            transform=ax.get_yaxis_transform(),
            family="monospace",
        )
fig.text(
    0.039,
    0.066,
    "The FCC replicates partition the confirmation. Rare observations make its three-error margin fragile.",
    color=mute,
    fontsize=10.7,
)
fig.text(
    0.039,
    0.030,
    "Both absolute comparisons remain unresolved. FCC trial versus #465 quote is −0.994 ± 0.758, outside this scale.",
    color=mute,
    fontsize=10.2,
)
fig.savefig(root / "gains.png", facecolor="white")
