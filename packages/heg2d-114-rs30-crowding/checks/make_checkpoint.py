"""Build checkpoint.npz for the packaged state from the pinned JSON records (commit 00423fe): python make_checkpoint.py OUT.npz."""
import sys
import numpy as np
import pinned as files

pinned = files.crowding()

z, rec, r = pinned._CKPT["square"]["alt114_30"], pinned._CKPT["residual_S74"], pinned._CROWD["114"]
np.savez(sys.argv[1], base=z["base"], patch=z["patch"], residual=z["residual"],
         inner=np.r_[rec["coeff"][:30], 114 * rec["offsetPerParticle"]], inner_gaussian=np.array(rec["coeff"][30]),
         outer=np.r_[r["coeff"], r["offset"]], fields=np.array(r["W"]), charge=np.array(r["charge"]),
         crowd=np.array(r["crowd"]))
print({k: v.shape for k, v in np.load(sys.argv[1]).items()}, r["bands"])
