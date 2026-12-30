"""Frozen BCC fourth-round transfer and independent FCC parent."""

import hashlib
from pathlib import Path

import engine
import numpy as np

root = Path(engine.__file__).resolve().parents[1]
here = Path(__file__).resolve().parent
AMP = "uHVW"
MOVE = "eEBCAL"


def read(path, sha):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == sha
    return dict(np.load(path, allow_pickle=False))


def load(rs):
    n, up, lattice = (136, 85, "fcc") if rs == 30 else (64, 64, "bcc")
    inst = dict(
        model="HEG3D",
        lattice=lattice,
        n_sites=n,
        boundary="P",
        params=dict(N_up=up, N_dn=n - up, rs=rs, twist="Gamma"),
    )
    if rs == 30:
        return inst, {
            "parent": read(
                root / "states/fcc_136_P_85_51_30/params.npz",
                "6f1ba2721ba9b33ed841568d544aaa950d3eecb64aace632cc487d7e8aad7877",
            )
        }
    sha = {
        80: "11ca6f79fadf8c1134bc3db2607e9a9b5d83d1ee0812227dab13413a5416a800",
        100: "49f5be3716f8c7b552a0907a7cf079dc174262774ff622019a40e1e0229278f2",
    }[rs]
    p = read(root / f"states/HEG3D/bcc_64_P_64_0_{rs}/params.npz", sha)
    old = read(
        here.parent / "bcc64/fourth.npz",
        "f4d7134bcd7d4e448fd8356d7ba6a77ec58dce7d50e103230312ab6bc58ad56d",
    )
    q = engine.complete(p)
    assert len(q["top"]) == 3
    for key in ("mid", "top", "f", "m"):
        q[key] = np.concatenate((q[key], old[key][-1:]))
    for k in AMP + MOVE + "JNOxXYhqD":
        q[k + "3"] = old[k + "3"]
    if rs == 80:
        assert q.keys() == old.keys()
        for k in q:
            np.testing.assert_array_equal(q[k], old[k], err_msg=k)

    def drop(group):
        return {**q, **{k + "3": np.zeros_like(q[k + "3"]) for k in group}}

    return inst, dict(
        parent=p, full=q, amplitude=drop(MOVE), move=drop(AMP), zero=drop(AMP + MOVE)
    )
