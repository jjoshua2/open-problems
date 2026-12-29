"""HEG pair planning at the 2.7.2 defaults. Times are seconds, never score evidence."""
import argparse
import math


def positive(value):
    number = float(value)
    if not math.isfinite(number) or number <= 0:
        raise argparse.ArgumentTypeError("expected a finite positive number")
    return number


def project(n, second, move, energy, burn_factor, cap_hours):
    # Match continuum.evaluate and the 50-move loop in collect.
    warm = max(2000, 20*n) * (n if second else 1)
    burn = 50 * math.ceil(warm * burn_factor / 50)
    samples = 65536
    moves = burn + samples // 128 * max(8, n)
    seconds = moves * move
    return moves, (seconds + samples * energy) / 3600, (3600 * cap_hours - seconds) / samples


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--electrons", type=int, default=114)
    p.add_argument("--move1", type=positive, help="all-electron transition on 128 chains")
    p.add_argument("--move2", type=positive, help="one-electron transition on 128 chains")
    p.add_argument("--energy1", type=positive, help="first energy path per sample")
    p.add_argument("--energy2", type=positive, help="independent second path per sample")
    p.add_argument("--burn1", type=positive, default=1, help="first burn multiplier (1 to 10)")
    p.add_argument("--burn2", type=positive, default=1, help="second burn multiplier (1 to 10)")
    p.add_argument("--hours", type=positive, default=4, help="sampling cap per score")
    a = p.parse_args()
    if a.electrons < 1 or not (1 <= a.burn1 <= 10 and 1 <= a.burn2 <= 10):
        p.error("use a positive electron count and burn multipliers in [1, 10]")
    inputs = [a.move1, a.move2, a.energy1, a.energy2]
    if a.electrons == 114 and all(x is None for x in inputs):
        print("114-electron scenario only. Tiled amplitudes proxy both moves, compiled first energy, original second.")
        inputs = [0.019875073432922365, 0.019875073432922365, 0.008181470446288586, 0.8948860466480255]
    elif any(x is None for x in inputs):
        p.error("supply all four timings together for a new scenario")
    total = 0
    for i, factor in enumerate((a.burn1, a.burn2)):
        count, hours, limit = project(a.electrons, bool(i), inputs[i], inputs[i+2], factor, a.hours)
        total += hours
        target = f"energy ceiling {limit:.6f} s/sample" if limit > 0 else "moves alone exhaust cap"
        print(f"score {i+1}: {count} transitions, {hours:.3f} h, {target}")
    print(f"pair projection {total:.3f} h excluding gates and unmeasured overhead")


if __name__ == "__main__":
    main()
