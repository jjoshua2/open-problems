"""Compare all 101 measured ranks at a fixed plotting scale within each pair."""

import json
from pathlib import Path

base = Path(__file__).resolve().parent
dark = "#142f44"
blue = "#3b6ba3"
green = "#017260"
muted = "#557182"


def panel(lines, x, y, where, limit, left, right, title):
    w, h = 364, 150
    lines.append(f'<g transform="translate({x} {y})">')
    lines.append(f'<text y="-18" font-size="16" font-weight="bold">{title}</text>')
    for k in [0, 100, 200, 300, 400]:
        if k <= limit:
            yy = h - k * h / limit
            lines.append(f'<path d="M0 {yy} h{w}" stroke="#d3e1ea"/>')
            lines.append(
                f'<text x="-9" y="{yy + 4}" text-anchor="end" fill="{muted}">{k}</text>'
            )
    for k in (1, 26, 51, 76, 101):
        xx = (k - 1) * w / 100
        lines.append(
            f'<text x="{xx}" y="{h + 18}" text-anchor="middle" fill="{muted}">{k}</text>'
        )
    for name, color, dash in ((left, blue, "6 3"), (right, green, "none")):
        row = json.loads((base / where / f"{name}.json").read_text())
        if len(row["ranks"]) != 101 or max(row["ranks"]) > limit:
            raise ValueError(name)
        pts = " ".join(
            f"{k * w / 100:.2f},{h - v * h / limit:.2f}"
            for k, v in enumerate(row["ranks"])
        )
        lines.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="2.5" stroke-dasharray="{dash}" points="{pts}"/>'
        )
        label = (
            f"{name}   peak {row['peak']}   ·   {row['sz_coefficients']:,} coefficients"
        )
        yy = h + 40 + (name == right) * 18
        lines.append(
            f'<path d="M0 {yy - 4}h22" stroke="{color}" stroke-width="2.5" stroke-dasharray="{dash}"/>'
        )
        lines.append(
            f'<text x="30" y="{yy}" fill="{color}" font-size="13">{label}</text>'
        )
    lines.append("</g>")


def main():
    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="940" height="660" viewBox="0 0 940 660">',
        "<title>Realized multiplets across H102 at one bohr</title>",
        '<rect width="100%" height="100%" fill="#fafcfd"/>',
        f'<g fill="{dark}" font-family="system-ui, sans-serif" font-size="12">',
        '<text x="38" y="37" font-size="24" font-weight="bold">Where the multiplets went</text>',
        f'<text x="38" y="60" font-size="14" fill="{muted}">H102 at one bohr   ·   Bond index along the chain vs retained multiplets   ·   Counts use spin-projected storage</text>',
    ]
    panel(lines, 65, 114, "b200", 300, "F200", "A200", "P256 compressed toward 200")
    panel(lines, 527, 114, "b256", 320, "F256", "A256", "P320 compressed toward 256")
    panel(
        lines,
        65,
        407,
        "b320",
        320,
        "F320",
        "A320",
        "Storage reduction under a 320 ceiling",
    )
    panel(
        lines,
        527,
        407,
        "transfer",
        400,
        "U320",
        "G320",
        "Extra sweep with the 200 profile rescaled",
    )
    lines.append("</g></svg>")
    (base / "ranks.svg").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
