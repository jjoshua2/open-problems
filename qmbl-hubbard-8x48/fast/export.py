import pathlib, sys
import numpy as np
p = np.load(sys.argv[1]); d = pathlib.Path(sys.argv[2]); d.mkdir(exist_ok=True)
for k, f in (("M_dn", "Mdn"), ("M_up", "Mup"), ("Vc", "Vc"), ("Vs", "Vs")):
    np.ascontiguousarray(p[k], dtype=np.float64).tofile(d / f"{f}.bin")
np.array([float(p[k]) for k in ("g_gutz", "g_dh1", "g_dh2")]).tofile(d / "g.bin")
