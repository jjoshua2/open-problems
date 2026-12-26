"""Rebuild the two-panel cut profile using only the standard library."""

import csv
from pathlib import Path

root = Path(__file__).resolve().parent


def values(path, key):
    with (root / path).open() as f:
        data = list(csv.DictReader(f))
    if [int(r["cut"]) for r in data] != list(range(1, 102)):
        raise ValueError(path)
    return [float(r[key]) for r in data]


def x(i):
    return 74 + 7.6 * (i - 1)


def line(x1, y1, x2, y2, color="#d9e1ea"):
    return f'<path d="M{x1} {y1}L{x2} {y2}" stroke="{color}"/>'


def text(x, y, t, sz=14, anchor="start", color="#192c41", weight=400):
    return f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{sz}" fill="{color}" font-weight="{weight}">{t}</text>'


blue, orange = "#116390", "#b74314"
svg = [
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 890 630" font-family="DejaVu Sans,Arial,sans-serif" role="img" aria-labelledby="title desc">',
    '<title id="title">One-bohr H102 cut profile</title>',
    '<desc id="desc">Single-cut losses for 90 multiplets peak on odd bonds near the center. Adaptive compression spends fewer ranks near the ends.</desc>',
    '<rect width="890" height="630" fill="#ffffff"/>',
    text(36, 38, "Where a uniform cap loses the most weight", 24, weight=700),
    text(36, 65, "H102 · 1 bohr · STO-6G · reference state P200", 15, color="#475d73"),
]


def panel(top, label, ticks, a, b, keys):
    def y(v):
        return round(top + 170 * (1 - v / ticks[-1]), 2)

    svg.append(text(38, top - 25, label, 16, weight=700))
    for j, (caption, color) in enumerate(zip(keys, (blue, orange), strict=True)):
        svg.append(text(570 + 123 * j, top - 25, caption, 14, color=color, weight=700))
    for value in ticks:
        svg.extend(
            [
                line(74, y(value), 834, y(value)),
                text(62, y(value) + 5, value, 14, "end"),
            ]
        )
    for i in (1, 11, 21, 31, 41, 51, 61, 71, 81, 91, 101):
        px = round(x(i), 1)
        svg.extend(
            [
                line(px, top, px, top + 170, "#edf0f4"),
                text(px, top + 191, i, 13, "middle"),
            ]
        )
    for curve, color in ((a, blue), (b, orange)):
        points = " ".join(f"{x(i):.1f},{y(v):.2f}" for i, v in curve)
        svg.append(
            f'<polyline points="{points}" fill="none" stroke="{color}" stroke-linejoin="round" stroke-width="2.6"/>'
        )


loss = [(i, v * 1e6) for i, v in enumerate(values("P200-cuts.csv", "D90"), 1)]
panel(
    130,
    "Omitted Schmidt weight at D = 90 (ppm)",
    [0, 4, 8, 12, 16],
    loss[1::2],
    loss[::2],
    ("Even cut", "Odd cut"),
)
panel(
    393,
    "Realized number of spin multiplets",
    [0, 30, 60, 90, 120],
    enumerate(values("realized.csv", "F90"), 1),
    enumerate(values("realized97.csv", "A97"), 1),
    ("Flat request", "Adjusted"),
)
svg.extend([text(454, 615, "Cut after atom", 15, "middle"), "</svg>"])
(root / "cuts.svg").write_text("\n".join(svg) + "\n")
