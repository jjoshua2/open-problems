"""Predict H102 storage from sector counts only. Run once per tag to limit memory."""

import argparse
import itertools
import json
import struct
import tempfile
from collections import Counter
from pathlib import Path


def projections(mults):
    """Convert {(charge, 2S): multiplicity} to {(charge, 2Sz): dimension}."""
    dims = Counter()
    for (n, s), m in mults.items():
        if s < 0 or (s - n) % 2 or m <= 0:
            raise ValueError((n, s, m))
        for z in range(-s, s + 1, 2):
            dims[n, z] += m
    return dict(dims)


def multiplicities(dims):
    out = {}
    for (n, z), value in dims.items():
        if z >= 0:
            count = value - dims.get((n, z + 2), 0)
            if count:
                out[n, z] = count
    if projections(out) != dims:
        raise ValueError("inconsistent projection dimensions")
    return out


def adjacent(left, right):
    """Use for either reduced spins or spin projections, with doubled labels."""
    return sum(
        m
        * (
            right.get((n, s), 0)
            + right.get((n + 2, s), 0)
            + right.get((n + 1, s - 1), 0)
            + right.get((n + 1, s + 1), 0)
        )
        for (n, s), m in left.items()
    )


def cost_profile(cuts, forms=None):
    """Per-site lists from positive SU(2) counts on all cuts, including both ends."""
    sz = [projections(cut) for cut in cuts]
    reduced = [adjacent(a, b) for a, b in itertools.pairwise(cuts)]
    projected = [adjacent(a, b) for a, b in itertools.pairwise(sz)]
    out = {"sz_coefficients": projected, "su2_coefficients": reduced}
    if forms is not None:
        if len(forms) != len(reduced) or set(forms) - set("LKRS"):
            raise ValueError("expected one-site block2 canonical form")
        out["tensor_bytes"] = [
            8 * reduced[i] + 30 + 20 * len(cuts[i + int(f in "LK")])
            for i, f in enumerate(forms)
        ]
    return out


def extra_cost(left, sector, right):
    """Increment in projected coefficients for one added multiplet between neighbors."""
    n, s = sector
    if s < 0 or (n - s) % 2:
        raise ValueError(sector)
    # For valid spin parities, there are min(s,t)+1 projection pairs per
    # physical spin choice. A single electron has two choices.
    return sum(
        count * (min(s, t) + 1) * (2 if abs(n - m) == 1 else 1)
        for neighbor, direction in ((left, -1), (right, 1))
        for (m, t), count in neighbor.items()
        if 0 <= direction * (m - n) <= 2
    )


def form_string(folder, tag):
    # The block2 0.5.4 checkpoint header precedes N one-byte fusion labels.
    buf = (folder / f"F.MPS.{tag}.-1").read_bytes()
    n, center, dot = struct.unpack_from("<iii", buf)
    if n != 102 or not 0 <= center < n:
        raise ValueError("expected H102")
    forms = buf[12 : 12 + n].decode("ascii")
    if dot == 1:
        return forms
    # A completed backward two-site sweep stores separate tensors again.
    # Its boundary C at site zero is fused left. Do not assume this for
    # intermediate two-site centers, which may store a combined tensor.
    if dot == 2 and center == 0 and forms == "C" + "R" * (n - 1):
        return "K" + forms[1:]
    raise ValueError("unsupported two-site layout")


def count_sectors(tables):
    """Read active cuts and measured per-site counts from a sequence of Sz tables."""
    actual = []
    cuts = [{(0, 0): 1}]
    for i, table in enumerate(tables):
        left, right = {}, {}
        for (n, z, p, q), mat in table.items():
            l, r = mat.shape
            if (
                left.setdefault((n, z), l) != l
                or right.setdefault((n + p, z + q), r) != r
            ):
                raise ValueError(("inconsistent dimensions", i))
        if multiplicities(left) != cuts[-1]:
            raise ValueError(("cut mismatch", i))
        cuts.append(multiplicities(right))
        actual.append(sum(mat.size for mat in table.values()))
    return cuts, actual


def inspect(folder, tag):
    from spin_check import blocks, load_sz

    if not __debug__:
        raise RuntimeError("keep spin_check assertions enabled")
    forms = form_string(folder, tag)
    with tempfile.TemporaryDirectory() as temp:
        _, state = load_sz(folder, tag, Path(temp))
        cuts, actual = count_sectors(
            blocks(t, i, 102) for i, t in enumerate(state.tensors)
        )
    if len(cuts) != 103 or cuts[-1] != {(102, 0): 1}:
        raise ValueError("wrong boundary")
    predicted = cost_profile(cuts, forms)
    for i, cut in enumerate(cuts[1:-1], 1):
        # Each coefficient touches its cut once. Sum the marginal costs of
        # all multiplets there and compare to both adjacent stored tables.
        total = sum(
            count * extra_cost(cuts[i - 1], sector, cuts[i + 1])
            for sector, count in cut.items()
        )
        if total != actual[i - 1] + actual[i]:
            raise ValueError(("incorrect marginal costs", i))
    sizes = [(folder / f"F.MPS.{tag}.{i}").stat().st_size for i in range(102)]
    for key, measured in (("sz_coefficients", actual), ("tensor_bytes", sizes)):
        for i, (x, y) in enumerate(zip(predicted[key], measured, strict=True)):
            if x != y:
                raise ValueError((tag, key, i, x, y))
    totals = {k: sum(v) for k, v in predicted.items()}
    ranks = [sum(c.values()) for c in cuts[1:-1]]
    reference = folder / f"{tag}.json"
    if reference.exists():
        saved = json.loads(reference.read_text())
        for key in ("sz_coefficients", "tensor_bytes"):
            if saved[key] != totals[key]:
                raise ValueError(("profile mismatch", tag, key))
        if saved["ranks"] != ranks:
            raise ValueError(("rank mismatch", tag))
    return dict(tag=tag, sites_checked=len(actual), peak=max(ranks), **totals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("tag")
    args = parser.parse_args()
    print(json.dumps(inspect(args.directory, args.tag)))
