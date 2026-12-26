"""Render measured ranks and energy differences in the three 200-budget comparisons."""

import json
from pathlib import Path

from summarize import migration

here = Path(__file__).resolve().parent
ink = "#122f43"
muted = "#4b6679"
tones = {"F": "#768490", "A": "#904602", "S": "#006a69"}


def write():
    scores = migration()
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="960" height="565" viewBox="0 0 960 565">',
        "<title>One sine shape across lengths and spacings</title>",
        '<rect width="100%" height="100%" fill="#fbfcfc"/>',
        f'<g font-family="DejaVu Sans, sans-serif" font-size="13" fill="{ink}">',
    ]

    def txt(x, y, label, fill=ink, size=13, anchor="start", weight="normal"):
        svg.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" fill="{fill}" font-size="{size}" font-weight="{weight}">{label}</text>'
        )

    def line(x, y, u, v, color="#d8e0e5", width=1, dash="none"):
        svg.append(
            f'<path d="M{x:.2f} {y:.2f} L{u:.2f} {v:.2f}" stroke="{color}" stroke-width="{width}" stroke-dasharray="{dash}"/>'
        )

    txt(33, 38, "Where extra multiplets help", size=24, weight="bold")
    txt(
        33,
        64,
        "Each curve shows actual ranks after one two-site sweep. Gains use a fresh contraction of the saved state.",
        muted,
        14,
    )
    for x, (t, desc) in zip(
        (36, 275, 587),
        [
            ("F", "Flat limit of 200"),
            ("A", "Profile from H102 at 1 bohr"),
            ("S", "Square root of sine"),
        ],
        strict=True,
    ):
        dash = {"F": "6 3", "A": "3 3", "S": "none"}[t]
        line(x, 92, x + 30, 92, tones[t], 3, dash)
        txt(x + 39, 97, desc, tones[t], 14)
    for k, (folder, n, R) in enumerate(
        [("70", 70, 1.4), ("102", 102, 1.4), ("70-r18", 70, 1.8)]
    ):
        x = 65 + k * 308
        w = 250
        txt(x + w / 2, 141, f"H{n} at {R} bohr", ink, 16, "middle", "bold")
        for m in (0, 100, 200):
            y = 330 - m * 0.70
            txt(x - 10, y + 4, str(m), muted, 12, "end")
            line(x, y, x + w, y)
        for cut in (1, n // 2, n - 1):
            xx = x + w * (cut - 1) / (n - 2)
            txt(xx, 350, str(cut), muted, 12, "middle")
        txt(x + w / 2, 370, "Bond index", muted, 12, "middle")
        for t in ("F", "S", "A"):
            p = json.loads((here / folder / (t + ".json")).read_text())
            pts = " ".join(
                f"{x + w * i / (n - 2):.2f},{330 - 0.70 * r:.2f}"
                for i, r in enumerate(p["ranks"])
            )
            dash = {"F": "6 3", "A": "3 3", "S": "none"}[t]
            svg.append(
                f'<polyline points="{pts}" fill="none" stroke="{tones[t]}" stroke-width="2.5" stroke-dasharray="{dash}"/>'
            )
        line(x - 24, 390, x + w, 390)
        for j, (label, at) in enumerate(
            [("Plan", x - 20), ("Gain", x + 122), ("Saved", x + w - 6)]
        ):
            txt(at, 414, label, muted, 13, "start" if not j else "end", "bold")
        for j, t in enumerate(("A", "S")):
            y = 441 + 26 * j
            row = next(row for row in scores if row[:3] == [n, R, t])
            txt(x - 20, y, "Learned" if t == "A" else "Sine", tones[t], 14)
            txt(x + 122, y, f"{float(row[-3]):+.5f}", tones[t], 14, "end")
            txt(x + w - 6, y, f"{float(row[-1]):+.2f}%", tones[t], 14, "end")
    line(30, 491, 930, 491)
    txt(
        33,
        517,
        "Gain is the energy reduction in µHa per atom relative to the flat sweep. Saved is the reduction in projected entries.",
        muted,
        13,
    )
    txt(
        33,
        539,
        "Positive values favor the adaptive arm. Both schedules allow a higher peak on central bonds.",
        muted,
        13,
    )
    svg.append("</g></svg>")
    (here / "shape.svg").write_text("\n".join(svg) + "\n")


if __name__ == "__main__":
    write()
