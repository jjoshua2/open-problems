"""Render the pilot trajectory as a standalone SVG with no plotting dependencies."""

from pathlib import Path
import json


def plot(d):
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="464" viewBox="0 0 1080 464" role="img" aria-labelledby="title desc">',
        '<title id="title">BCC order by starting configuration, 64 electrons at rs 100</title>',
        '<desc id="desc">Uniform starts warm up first. Both groups then move. Production shows 64-block means on a finer vertical scale with chain standard errors.</desc>',
        '<rect width="1080" height="464" fill="#ffffff"/>',
        '<g font-family="DejaVu Sans, Arial, sans-serif">',
    ]

    def label(x, y, v, size=13, color="#354c61", anchor="start", bold=False):
        out.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{color}" text-anchor="{anchor}" font-weight="{700 if bold else 400}">{v}</text>'
        )

    def line(x, y, u, v, c, w=1):
        out.append(
            f'<path d="M{x:.1f} {y:.1f}L{u:.1f} {v:.1f}" stroke="{c}" stroke-width="{w}" fill="none"/>'
        )

    label(
        29,
        40,
        "How BCC lattice order changes during sampling",
        24,
        "#122942",
        bold=True,
    )
    label(
        30,
        68,
        "64 electrons at rs 100    /    12 chains per start    /    Higher values indicate stronger lattice order",
        15,
    )
    colors = ["#126597", "#ba451d"]
    for i, name in enumerate(["Ordered", "Uniform"]):
        x = 790 + i * 130
        line(x, 34, x + 28, 34, colors[i], 3)
        label(x + 36, 39, name, 14, colors[i], bold=True)

    def panel(left, width, title, caption, rows, ticks, xticks, errors=False):
        label(left, 116, title, 16, "#122942", bold=True)
        x = lambda n: left + width * n / (len(rows) - 1)
        y = lambda v: 352 - 208 * (v - ticks[0]) / (ticks[-1] - ticks[0])
        for value in ticks:
            line(left, y(value), left + width, y(value), "#dce5ed")
            label(left - 9, y(value) + 4, f"{value:.2f}", 12, anchor="end")
        for i, value in xticks:
            label(x(i), 373, value, 12, anchor="middle")
        for k, c in zip(["ordered", "uniform"], colors):
            points = []
            for i, row in enumerate(rows):
                v, e = row[k]
                a, b = x(i), y(v)
                points.append(f"{a:.1f},{b:.1f}")
                if errors:
                    assert ticks[0] <= v - e <= v + e <= ticks[-1]
                    line(a, y(v - e), a, y(v + e), c, 1.2)
                    out.append(
                        f'<circle cx="{a:.1f}" cy="{b:.1f}" r="3.2" fill="{c}"/>'
                    )
            out.append(
                f'<polyline points="{" ".join(points)}" fill="none" stroke="{c}" stroke-width="2.3" stroke-linejoin="round"/>'
            )
        label(left + width / 2, 400, caption, 14, anchor="middle")

    warm = d["warm"]
    ticks = [0, 0.08, 0.16, 0.24, 0.32]
    panel(
        68,
        236,
        "Uniform chains only",
        "Plain moves",
        warm[:29],
        ticks,
        [(0, 0), (14, 700), (28, 1400)],
    )
    panel(
        372,
        236,
        "Joint warm-up",
        "Drift moves",
        warm[28:],
        ticks,
        [(0, 0), (25, 250), (50, 500)],
    )
    panel(
        688,
        350,
        "Production   /   closer view",
        "Block ending at",
        d["order_by_64"],
        [0.12, 0.14, 0.16, 0.18, 0.20],
        [(0, 64), (3, 256), (7, 512), (11, 768), (15, 1024)],
        True,
    )
    label(
        30,
        441,
        "Each production point averages 64 blocks. Bars show one standard error across the 12 chain means.",
        14,
    )
    return "\n".join(out + ["</g>", "</svg>"]) + "\n"


if __name__ == "__main__":
    Path("order.svg").write_text(plot(json.loads(Path("pilot-order.json").read_text())))
