"""Frozen after the two 64/32 updates. No 128 feedback."""

from run import np, read, save


def transfer(rs, n, tw):
    assert n in (64, 128) and tw in (0, 1) and (tw == 0 or n == 128)
    p = np.array(read("release/data/fitt1")["p"])
    p[[39, 72, 98, 99]] *= n / 64
    p[1:19] *= np.sqrt(rs / 32)
    p[101] = tw
    return p


if __name__ == "__main__":
    for n, t in [(64, 0), (128, 0), (128, 1)]:
        for rs in [30, 31, 32, 33]:
            save(
                f"x{n}_{rs}_1{t}",
                dict(p=transfer(rs, n, t), source="fitt1", rs=rs, n=n, tw=t),
            )
