"""Plot the two distinct FCC diagnostics directly from the compact reports."""

from pathlib import Path
import json
from html import escape
import numpy as np


def run():
    m = json.loads(Path("mixed.json").read_text())
    d = json.loads(Path("warm.json").read_text())
    s = json.loads(Path("starts.json").read_text())
    a, b = np.array(m["low_counts"])[:, :21]
    top = s["top"]
    x, y = np.array(s["counts"])
    assert np.array_equal(x, d["influence"]["short"]["total_by_start"])
    assert np.array_equal(y, d["influence"]["long"]["total_by_start"])
    ink = "#14283e"
    gray = "#445d70"
    orange = "#b24619"
    blue = "#006f83"
    rule = "#dce5ea"
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="520" viewBox="0 0 1080 520">',
        "<title>FCC 136 at rs 30. Matched launches and production by starting position in separate tests.</title>",
        '<rect width="1080" height="520" fill="#ffffff"/>',
        '<g font-family="DejaVu Sans, sans-serif">',
    ]

    def rect(px, py, w, h, c):
        svg.append(f'<rect x="{px}" y="{py}" width="{w}" height="{h}" fill="{c}"/>')

    def label(px, py, t, size=16, color=ink, bold=False, align="start"):
        svg.append(
            f'<text x="{px}" y="{py}" fill="{color}" font-size="{size}" font-weight="{700 if bold else 400}" text-anchor="{align}">{escape(str(t))}</text>'
        )

    label(32, 41, "FCC 136    /    What changes after launch?", 28, ink, True)
    label(
        32,
        73,
        "Two independent tests at rₛ = 30. Each panel uses its own set of matched initial positions.",
        18,
        gray,
    )
    rect(32, 92, 1014, 1, rule)
    label(32, 127, "Low-amplitude starts out of 128", 20, ink, True)
    label(563, 127, "Large effects on the energy difference", 20, ink, True)
    label(32, 154, "Log magnitude below −200 during warm-up", 16, gray)
    label(563, 154, "Count above the pilot cutoff in 32 draws per start", 16, gray)
    for left, txt, c in [
        (38, "Drift only", orange),
        (212, "7 drift + 3 plain", blue),
        (571, "200 drift moves", orange),
        (804, "600 drift moves", blue),
    ]:
        rect(left, 178, 14, 14, c)
        label(left + 22, 191, txt, 16, c, True)
    for i in (0, 32, 64, 96, 128):
        yy = 408 - i * 1.5
        rect(78, yy, 406, 1, rule)
        label(68, yy + 5, i, 15, gray, align="end")
    for i in (0, 50, 100, 150, 200):
        label(78 + 2 * i, 434, i, 15, gray, align="middle")
    for path, c in [(b, blue), (a, orange)]:
        pts = " ".join(f"{78 + 20 * i},{408 - v * 1.5}" for i, v in enumerate(path))
        svg.append(
            f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="4" stroke-linejoin="round"/>'
        )
        label(490, 413 - path[-1] * 1.5, path[-1], 16, c, True)
    label(278, 464, "Proposals per start", 16, gray, align="middle")
    rect(605 + 18 * top, 208, 18, 203, "#ffefd3")
    for i in (0, 2, 4, 6, 8, 10):
        yy = 408 - 19 * i
        rect(605, yy, 432, 1, rule)
        label(594, yy + 5, i, 15, gray, align="end")
    for i in range(len(x)):
        for k, z, c in [(2, x[i], orange), (9, y[i], blue)]:
            rect(605 + 18 * i + k, 408 - 19 * z, 6, 19 * z, c)
        if i % 4 == 0 or i == 23:
            label(
                614 + 18 * i, 434, i, 15, ink if i == top else gray, i == top, "middle"
            )
    label(820, 464, "Starting position (zero-based)", 16, gray, align="middle")
    label(
        32,
        499,
        f"Mixed warm-up left {b[-1]} below the cutoff after 200 moves.",
        16,
        ink,
        True,
    )
    label(
        563,
        499,
        f"Start {top} contributed {x[top]} of {sum(x)} and {y[top]} of {sum(y)} large effects.",
        16,
        ink,
        True,
    )
    svg.append("</g></svg>")
    Path("launch.svg").write_text("\n".join(svg) + "\n")


if __name__ == "__main__":
    run()
