"""Validate all frozen chunks and select the stored coordinates for x64 checks."""

import hashlib
import os
import json
from pathlib import Path

import numpy as np
from frozen import base, digest

BCC = (1006441, 1006442)
SCREEN = (1363071, 1363072)
CONFIRM = (1363081, 1363082, 1363083, 1363084)
REVERSE = (1363091, 1363092, 1363093, 1363094)


def read(path):
    return json.loads(Path(path).read_text())


def layout(seeds):
    assert seeds in (SCREEN, CONFIRM, REVERSE)
    stride = 8 if seeds == SCREEN else 4
    order = np.arange(8 * len(seeds)).reshape(len(seeds), 2, 4)
    return stride, order.transpose(1, 0, 2).reshape(-1)


def directory(seed):
    family = "bcc" if seed in BCC else "fcc"
    return Path("banks") / f"measurements-{family}-{seed}"


def check_positions(seed, key, record):
    source = Path(str(directory(seed)).replace("measurements-", "positions-"))
    x = np.load(source / (key + "-positions.npy"), mmap_mode="r")
    assert hashlib.sha256(x.tobytes()).hexdigest() == str(record["positions"])
    return x


def bank(seed, verify_positions=None):
    if verify_positions is None:
        verify_positions = os.environ.get("GAS_MEASUREMENTS_ONLY") != "1"
    bcc = seed in BCC
    assert bcc or seed in SCREEN + CONFIRM + REVERSE
    size, stride = (256, 2) if bcc else (128, 8 if seed in SCREEN else 4)
    root = directory(seed)
    gate = read(root / "native.json")
    trial = base.parent / "gas-refit/bcc/joint.npz" if bcc else base / "fcc/robust.npz"
    assert gate["passed"] and gate["trial"] == digest(trial)
    if not bcc:
        probe = read(root / "probe.json")
        assert probe["passed"] and probe["binary"] == gate["binary"]

    def get(tag):
        path = root / f"{seed}-{tag}.npz"
        with np.load(path, allow_pickle=False) as z:
            v = dict(z)
        assert int(v["seed"]) == seed and str(v["binary"]) == gate["binary"]
        if "positions" in v and verify_positions:
            check_positions(seed, path.stem, v)
        return v

    w = get("warm")
    entry = w if bcc else get("launch")
    assert str(entry["sha"]) == gate["trial"]
    info = dict(
        seed=seed,
        binary=gate["binary"],
        trial=gate["trial"],
        native_seconds=gate["seconds"],
        state=gate["state"],
        engine=gate["engine"],
    )
    if bcc:
        info.update(
            tau=float(w["tau"]),
            burn=float(w["burn"]),
            warm_order=w["warm"].reshape(-1, 2, 32).mean(2).tolist(),
        )
    else:
        a = entry
        assert int(w["first"]) == -128
        np.testing.assert_array_equal(
            a["widths"][1:], np.load(base / "fcc/fresh.npz")["warm"][:, 0]
        )
        np.testing.assert_array_equal(
            np.sort(a["labels"], axis=1), np.tile(np.arange(136), (8, 1))
        )
        z = a["initial"].reshape(8, 136, 3)[np.arange(8)[:, None], a["labels"]]
        np.testing.assert_array_equal(z.reshape(8, -1), a["changed"])
        info.update(
            launch=float(a["seconds"]),
            burn=float(w["seconds"]),
            before=a["before"].tolist(),
            after=a["after"].tolist(),
            final_warm_spin=w["d"][-1].tolist(),
            opposed=bool(a["after"][:4].min() > a["after"][4:].max()),
        )
    chunks = []
    for i in range(0, size * 16, size):
        a = get(f"{i:04d}")
        assert int(a["first"]) == i and float(a["seconds"]) > 0
        assert len(str(a["positions"])) == 64
        assert ((a["accept"] >= 0) & (a["accept"] <= 1)).all()
        assert json.loads(str(a["rng"]))["bit_generator"] == "PCG64"
        if bcc:
            assert a["rows"].shape == (128, 64, 4) and a["other"].shape == (32, 64, 4)
            assert a["ql"].shape == (256, 64, 2) and (abs(a["signs"]) == 1).all()
            np.testing.assert_allclose(
                a["rows"][:, :, 1], a["ql"][1::2, :, 1], atol=1e-7, rtol=0
            )
        else:
            assert a["rows"].shape == (2, 128 // stride, 8, 5)
            assert a["d"].shape == (128, 8) and a["fields"].shape == (128, 8, 4)
            assert (abs(a["fields"][:, :, [1, 3]]) == 1).all()
            for j in range(2):
                np.testing.assert_allclose(
                    a["rows"][j, :, :, 1:3],
                    a["fields"][stride - 1 :: stride, :, 2 * j : 2 * j + 2],
                    rtol=0,
                    atol=1e-7,
                )
        chunks.append(a)
    keys = (
        ("rows", "other", "signs", "ql", "accept")
        if bcc
        else ("rows", "fields", "d", "accept")
    )
    data = {
        k: np.concatenate([a[k] for a in chunks], axis=int(k == "rows" and not bcc))
        for k in keys
    }
    assert all(np.isfinite(v).all() for v in data.values())
    info.update(
        seconds=sum(float(a["seconds"]) for a in chunks),
        hashes=[str(a["positions"]) for a in chunks],
        acceptance=data["accept"].mean(0).tolist(),
    )
    assert len(set(info["hashes"])) == 16
    return info, data


def liquid(seeds):
    _, order = layout(seeds)
    info, arms = zip(*(bank(seed) for seed in seeds))
    rows = np.concatenate([b["rows"] for b in arms], axis=2)[:, :, order, :]
    f, d = [
        np.concatenate([b[key] for b in arms], axis=1)[:, order]
        for key in ("fields", "d")
    ]
    return rows, f, d, info


def event(seeds, index, bcc_seed=None):
    t, c = map(int, index)
    if bcc_seed is None:
        stride, order = layout(seeds)
        seed = seeds[order[c] // 8]
        c = int(order[c] % 8)
        k = stride * (t + 1) - 1
        chunk = 128
    else:
        seed, k, chunk = bcc_seed, t, 256
    return dict(key=f"{seed}-{(k // 128) * chunk:04d}", local=k % 128, chain=c)
